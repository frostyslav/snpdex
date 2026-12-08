// Package store keeps the genome and the reference data in one SQLite file
// and caches the matched findings.
package store

import (
	"context"
	"database/sql"
	"encoding/json"
	"errors"
	"fmt"
	"os"
	"path/filepath"
	"strconv"
	"strings"
	"time"

	_ "modernc.org/sqlite" // registers the "sqlite" driver

	"github.com/frostyslav/snpdex/internal/catalog"
	"github.com/frostyslav/snpdex/internal/clinpgx"
	"github.com/frostyslav/snpdex/internal/clinvar"
	"github.com/frostyslav/snpdex/internal/genome"
	"github.com/frostyslav/snpdex/internal/gwas"
)

// FileName is the database file inside the data directory.
const FileName = "snpdex.db"

// migrations create and upgrade the schema. Entry i upgrades a database whose
// PRAGMA user_version is i, so a new database runs all of them. Never edit an
// entry that has been released; append a new one.
var migrations = []string{`
CREATE TABLE meta (
	key   TEXT PRIMARY KEY,
	value TEXT NOT NULL
) WITHOUT ROWID;

CREATE TABLE genome (
	rsid     TEXT PRIMARY KEY,
	chrom    TEXT NOT NULL,
	pos      INTEGER NOT NULL,
	genotype TEXT NOT NULL -- two letters, sorted; "--" is a no-call
) WITHOUT ROWID;

CREATE TABLE source (
	name       TEXT PRIMARY KEY,
	version    TEXT NOT NULL,
	url        TEXT NOT NULL,
	updated_at TEXT NOT NULL,
	records    INTEGER NOT NULL
) WITHOUT ROWID;

CREATE TABLE clinvar (
	variation_id  INTEGER PRIMARY KEY,
	rsid          TEXT NOT NULL,
	chrom         TEXT NOT NULL,
	pos           INTEGER NOT NULL,
	ref           TEXT NOT NULL,
	alt           TEXT NOT NULL,
	genes         TEXT NOT NULL, -- JSON array
	significance  TEXT NOT NULL,
	class         TEXT NOT NULL,
	review_status TEXT NOT NULL,
	stars         INTEGER NOT NULL,
	conditions    TEXT NOT NULL, -- JSON array
	max_af        REAL           -- NULL when no frequency is reported
);
CREATE INDEX clinvar_rsid ON clinvar (rsid);

CREATE TABLE pgx_annotation (
	id         TEXT PRIMARY KEY,
	rsid       TEXT NOT NULL,
	gene       TEXT NOT NULL,
	level      TEXT NOT NULL,
	categories TEXT NOT NULL, -- JSON array
	drugs      TEXT NOT NULL, -- JSON array
	phenotypes TEXT NOT NULL, -- JSON array
	url        TEXT NOT NULL
) WITHOUT ROWID;
CREATE INDEX pgx_annotation_rsid ON pgx_annotation (rsid);

CREATE TABLE pgx_genotype (
	annotation_id TEXT NOT NULL REFERENCES pgx_annotation (id) ON DELETE CASCADE,
	genotype      TEXT NOT NULL,
	text          TEXT NOT NULL,
	function      TEXT NOT NULL,
	PRIMARY KEY (annotation_id, genotype)
) WITHOUT ROWID;
`,
	// 1: GWAS Catalog. The catalog lists an association once per study;
	// gwas_association holds one row per variant, risk allele and trait, from
	// the study with the smallest p-value, and gwas_study holds each study once.
	`
CREATE TABLE gwas_study (
	accession TEXT PRIMARY KEY,
	pubmed    TEXT NOT NULL,
	author    TEXT NOT NULL,
	journal   TEXT NOT NULL,
	date      TEXT NOT NULL,
	title     TEXT NOT NULL
) WITHOUT ROWID;

CREATE TABLE gwas_association (
	rsid      TEXT NOT NULL,
	allele    TEXT NOT NULL,                -- risk allele as reported: A, C, G or T
	trait     TEXT NOT NULL COLLATE NOCASE,
	gene      TEXT NOT NULL,
	p_value   TEXT NOT NULL,                -- as reported; may be below the float64 range
	mlog_p    REAL NOT NULL,
	effect    TEXT NOT NULL,
	risk_af   REAL,                         -- NULL when not reported
	accession TEXT NOT NULL REFERENCES gwas_study (accession),
	studies   INTEGER NOT NULL,
	PRIMARY KEY (rsid, allele, trait)
) WITHOUT ROWID;
`,
	// 2: catalogues that add detail to the findings. condition_ids holds the
	// database IDs of each ClinVar condition (JSON array of arrays); it is empty
	// for records imported before this migration until ClinVar is downloaded again.
	`
ALTER TABLE clinvar ADD COLUMN condition_ids TEXT NOT NULL DEFAULT '[]';
CREATE TABLE trait_category (
	trait    TEXT NOT NULL COLLATE NOCASE,
	category TEXT NOT NULL,
	PRIMARY KEY (trait, category)
) WITHOUT ROWID;
CREATE TABLE inheritance (
	cui  TEXT NOT NULL, -- MedGen concept ID of the condition
	mode TEXT NOT NULL, -- AD, AR, XLD, XLR, XL, YL or MT
	PRIMARY KEY (cui, mode)
) WITHOUT ROWID;
CREATE TABLE clingen_validity (
	gene           TEXT NOT NULL,
	mondo          TEXT NOT NULL,
	disease        TEXT NOT NULL,
	moi            TEXT NOT NULL,
	classification TEXT NOT NULL,
	url            TEXT NOT NULL,
	date           TEXT NOT NULL,
	PRIMARY KEY (gene, mondo)
) WITHOUT ROWID;
`,
	// 3: SNPedia genotype ratings. allele1 and allele2 are as SNPedia writes
	// them, sorted, on the strand named by orientation.
	`
CREATE TABLE snpedia_genotype (
	rsid        TEXT NOT NULL,
	allele1     TEXT NOT NULL,
	allele2     TEXT NOT NULL,
	magnitude   REAL NOT NULL,
	repute      TEXT NOT NULL, -- Good, Bad or empty
	summary     TEXT NOT NULL,
	gene        TEXT NOT NULL,
	orientation TEXT NOT NULL, -- plus, minus or empty
	PRIMARY KEY (rsid, allele1, allele2)
) WITHOUT ROWID;
`,
}

// schemaVersion is stored in PRAGMA user_version.
var schemaVersion = len(migrations)

// Source names.
const (
	SourceClinVar = catalog.ClinVar
	SourceClinPGx = catalog.ClinPGx
	SourceGWAS    = catalog.GWAS
	SourceEFO     = catalog.EFO
	SourceMedGen  = catalog.MedGen
	SourceClinGen = catalog.ClinGen
	SourceSNPedia = catalog.SNPedia
)

// SourceInfo describes one imported reference data set.
type SourceInfo struct {
	Name      string    `json:"name"`
	Version   string    `json:"version"`
	URL       string    `json:"url"`
	UpdatedAt time.Time `json:"updated_at"`
	Records   int       `json:"records"`
}

// DB is the SQLite database. It is safe for concurrent use, including by
// several processes: a server can keep reading while "snpdex update" writes.
type DB struct {
	sql  *sql.DB
	path string
}

// OpenDB opens or creates the database in dir. The directory and the file are
// readable by their owner only, because the file holds genetic data.
func OpenDB(dir string) (*DB, error) {
	if err := os.MkdirAll(dir, 0o700); err != nil {
		return nil, err
	}
	path := filepath.Join(dir, FileName)
	// Create the file ourselves so it gets mode 0600. SQLite gives the -wal and
	// -shm files the same mode as the database.
	f, err := os.OpenFile(path, os.O_RDWR|os.O_CREATE, 0o600)
	if err != nil {
		return nil, err
	}
	if err := f.Close(); err != nil {
		return nil, err
	}
	dsn := path + "?_pragma=busy_timeout(15000)&_pragma=journal_mode(WAL)&_pragma=foreign_keys(1)" +
		"&_pragma=synchronous(NORMAL)&_pragma=temp_store(MEMORY)"
	sqlDB, err := sql.Open("sqlite", dsn)
	if err != nil {
		return nil, err
	}
	db := &DB{sql: sqlDB, path: path}
	if err := db.migrate(context.Background()); err != nil {
		_ = sqlDB.Close()
		return nil, err
	}
	return db, nil
}

// Path returns the database file.
func (db *DB) Path() string { return db.path }

// Close closes the database.
func (db *DB) Close() error { return db.sql.Close() }

func (db *DB) migrate(ctx context.Context) error {
	var v int
	if err := db.sql.QueryRowContext(ctx, "PRAGMA user_version").Scan(&v); err != nil {
		return fmt.Errorf("reading schema version: %w", err)
	}
	switch {
	case v == schemaVersion:
		return nil
	case v > schemaVersion:
		return fmt.Errorf("%s was created by a newer snpdex (schema %d, this version knows %d)", db.path, v, schemaVersion)
	}
	return db.tx(ctx, func(tx *sql.Tx) error {
		for i := v; i < schemaVersion; i++ {
			if _, err := tx.ExecContext(ctx, migrations[i]); err != nil {
				return fmt.Errorf("upgrading the schema to version %d: %w", i+1, err)
			}
		}
		_, err := tx.ExecContext(ctx, "PRAGMA user_version = "+strconv.Itoa(schemaVersion))
		return err
	})
}

func (db *DB) tx(ctx context.Context, fn func(*sql.Tx) error) error {
	tx, err := db.sql.BeginTx(ctx, nil)
	if err != nil {
		return err
	}
	if err := fn(tx); err != nil {
		_ = tx.Rollback()
		return err
	}
	return tx.Commit()
}

// bump increments the generation counter. Every write does this, so readers
// in other processes can tell that the data changed.
func bump(ctx context.Context, tx *sql.Tx) error {
	_, err := tx.ExecContext(ctx, `INSERT INTO meta (key, value) VALUES ('generation', '1')
		ON CONFLICT (key) DO UPDATE SET value = CAST(value AS INTEGER) + 1`)
	return err
}

// Generation returns a number that changes whenever the data changes.
func (db *DB) Generation(ctx context.Context) (int64, error) {
	var s string
	err := db.sql.QueryRowContext(ctx, "SELECT value FROM meta WHERE key = 'generation'").Scan(&s)
	if errors.Is(err, sql.ErrNoRows) {
		return 0, nil
	}
	if err != nil {
		return 0, err
	}
	return strconv.ParseInt(s, 10, 64)
}

// SaveGenome replaces the stored genome.
func (db *DB) SaveGenome(ctx context.Context, g *genome.Genome) error {
	meta, err := json.Marshal(g.Meta)
	if err != nil {
		return err
	}
	return db.tx(ctx, func(tx *sql.Tx) error {
		if _, err := tx.ExecContext(ctx, "DELETE FROM genome"); err != nil {
			return err
		}
		stmt, err := tx.PrepareContext(ctx, "INSERT INTO genome (rsid, chrom, pos, genotype) VALUES (?, ?, ?, ?)")
		if err != nil {
			return err
		}
		defer func() { _ = stmt.Close() }()
		for _, c := range g.Calls {
			if _, err := stmt.ExecContext(ctx, c.RSID, c.Chrom, c.Pos, c.Raw()); err != nil {
				return fmt.Errorf("saving %s: %w", c.RSID, err)
			}
		}
		if _, err := tx.ExecContext(ctx, `INSERT INTO meta (key, value) VALUES ('genome', ?)
			ON CONFLICT (key) DO UPDATE SET value = excluded.value`, string(meta)); err != nil {
			return err
		}
		return bump(ctx, tx)
	})
}

// LoadGenome returns the stored genome, or nil if none was imported.
func (db *DB) LoadGenome(ctx context.Context) (*genome.Genome, error) {
	var metaJSON string
	err := db.sql.QueryRowContext(ctx, "SELECT value FROM meta WHERE key = 'genome'").Scan(&metaJSON)
	if errors.Is(err, sql.ErrNoRows) {
		return nil, nil
	}
	if err != nil {
		return nil, err
	}
	g := &genome.Genome{}
	if err := json.Unmarshal([]byte(metaJSON), &g.Meta); err != nil {
		return nil, fmt.Errorf("reading genome metadata: %w", err)
	}
	rows, err := db.sql.QueryContext(ctx, "SELECT rsid, chrom, pos, genotype FROM genome ORDER BY rsid")
	if err != nil {
		return nil, err
	}
	defer func() { _ = rows.Close() }()
	for rows.Next() {
		var c genome.Call
		var gt string
		if err := rows.Scan(&c.RSID, &c.Chrom, &c.Pos, &gt); err != nil {
			return nil, err
		}
		if len(gt) != 2 {
			return nil, fmt.Errorf("genome: bad genotype %q for %s", gt, c.RSID)
		}
		c.A1, c.A2 = gt[0], gt[1]
		g.Calls = append(g.Calls, c)
	}
	return g, rows.Err()
}

func setSource(ctx context.Context, tx *sql.Tx, s SourceInfo) error {
	_, err := tx.ExecContext(ctx, `INSERT INTO source (name, version, url, updated_at, records) VALUES (?, ?, ?, ?, ?)
		ON CONFLICT (name) DO UPDATE SET version = excluded.version, url = excluded.url,
		updated_at = excluded.updated_at, records = excluded.records`,
		s.Name, s.Version, s.URL, s.UpdatedAt.UTC().Format(time.RFC3339), s.Records)
	return err
}

// Sources lists the imported reference data sets.
func (db *DB) Sources(ctx context.Context) ([]SourceInfo, error) {
	rows, err := db.sql.QueryContext(ctx, "SELECT name, version, url, updated_at, records FROM source ORDER BY name")
	if err != nil {
		return nil, err
	}
	defer func() { _ = rows.Close() }()
	var out []SourceInfo
	for rows.Next() {
		var s SourceInfo
		var at string
		if err := rows.Scan(&s.Name, &s.Version, &s.URL, &at, &s.Records); err != nil {
			return nil, err
		}
		s.UpdatedAt, _ = time.Parse(time.RFC3339, at)
		out = append(out, s)
	}
	return out, rows.Err()
}

func mustJSON(v []string) string {
	if v == nil {
		v = []string{}
	}
	b, _ := json.Marshal(v) // marshaling a []string cannot fail
	return string(b)
}

func mustJSON2(v [][]string) string {
	if v == nil {
		v = [][]string{}
	}
	b, _ := json.Marshal(v) // marshaling a [][]string cannot fail
	return string(b)
}

func fromJSON2(s string) [][]string {
	var v [][]string
	_ = json.Unmarshal([]byte(s), &v) // see fromJSON
	return v
}

func fromJSON(s string) []string {
	var v []string
	_ = json.Unmarshal([]byte(s), &v) // written by mustJSON; an empty list on damage is fine
	return v
}

// ReplaceClinVar replaces all ClinVar records in one transaction. each calls
// add for every record and returns the release version, which is only known
// once the file is read. Readers see the old data until the transaction
// commits. It returns the number of records stored.
func (db *DB) ReplaceClinVar(ctx context.Context, src SourceInfo, each func(add func(*clinvar.Record) error) (string, error)) (int, error) {
	n := 0
	err := db.tx(ctx, func(tx *sql.Tx) error {
		if _, err := tx.ExecContext(ctx, "DELETE FROM clinvar"); err != nil {
			return err
		}
		stmt, err := tx.PrepareContext(ctx, `INSERT OR REPLACE INTO clinvar (variation_id, rsid, chrom, pos, ref, alt, genes,
			significance, class, review_status, stars, conditions, condition_ids, max_af) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)`)
		if err != nil {
			return err
		}
		defer func() { _ = stmt.Close() }()
		version, err := each(func(r *clinvar.Record) error {
			var af any
			if r.HasAF {
				af = r.MaxAF
			}
			if _, err := stmt.ExecContext(ctx, r.VariationID, r.RSID, r.Chrom, r.Pos, r.Ref, r.Alt, mustJSON(r.Genes),
				r.Significance, string(r.Class), r.ReviewStatus, r.Stars, mustJSON(r.Conditions), mustJSON2(r.ConditionIDs), af); err != nil {
				return err
			}
			n++
			return nil
		})
		if err != nil {
			return err
		}
		src.Name, src.Records = SourceClinVar, n
		if version != "" {
			src.Version = version
		}
		if err := setSource(ctx, tx, src); err != nil {
			return err
		}
		return bump(ctx, tx)
	})
	if err != nil {
		return 0, err
	}
	return n, nil
}

// ReplaceClinPGx replaces all ClinPGx annotations in one transaction.
func (db *DB) ReplaceClinPGx(ctx context.Context, src SourceInfo, anns []clinpgx.Annotation) (int, error) {
	err := db.tx(ctx, func(tx *sql.Tx) error {
		if _, err := tx.ExecContext(ctx, "DELETE FROM pgx_annotation"); err != nil {
			return err
		}
		insA, err := tx.PrepareContext(ctx, `INSERT OR REPLACE INTO pgx_annotation (id, rsid, gene, level, categories, drugs, phenotypes, url)
			VALUES (?, ?, ?, ?, ?, ?, ?, ?)`)
		if err != nil {
			return err
		}
		defer func() { _ = insA.Close() }()
		insG, err := tx.PrepareContext(ctx, `INSERT OR REPLACE INTO pgx_genotype (annotation_id, genotype, text, function) VALUES (?, ?, ?, ?)`)
		if err != nil {
			return err
		}
		defer func() { _ = insG.Close() }()
		for _, a := range anns {
			if _, err := insA.ExecContext(ctx, a.ID, a.RSID, a.Gene, a.Level, mustJSON(a.Categories), mustJSON(a.Drugs), mustJSON(a.Phenotypes), a.URL); err != nil {
				return err
			}
			for _, g := range a.Genotypes {
				if _, err := insG.ExecContext(ctx, a.ID, g.Genotype, g.Text, g.Function); err != nil {
					return err
				}
			}
		}
		src.Name, src.Records = SourceClinPGx, len(anns)
		if err := setSource(ctx, tx, src); err != nil {
			return err
		}
		return bump(ctx, tx)
	})
	if err != nil {
		return 0, err
	}
	return len(anns), nil
}

// ReplaceGWAS replaces all GWAS Catalog associations in one transaction. each
// calls add for every row of the catalog and returns the release version,
// which is only known once the file is read. Rows for the same variant, risk
// allele and trait (ignoring case) are merged into the one with the smallest
// p-value, with the number of distinct studies. It returns the number of
// merged associations stored.
func (db *DB) ReplaceGWAS(ctx context.Context, src SourceInfo, each func(add func(*gwas.Association) error) (string, error)) (int, error) {
	n := 0
	err := db.tx(ctx, func(tx *sql.Tx) error {
		for _, q := range []string{
			"DELETE FROM gwas_association",
			"DELETE FROM gwas_study",
			"DROP TABLE IF EXISTS temp.gwas_row",
			`CREATE TEMP TABLE gwas_row (
				rsid TEXT NOT NULL, allele TEXT NOT NULL, trait TEXT NOT NULL COLLATE NOCASE, gene TEXT NOT NULL,
				p_value TEXT NOT NULL, mlog_p REAL NOT NULL, effect TEXT NOT NULL, risk_af REAL, accession TEXT NOT NULL)`,
		} {
			if _, err := tx.ExecContext(ctx, q); err != nil {
				return err
			}
		}
		row, err := tx.PrepareContext(ctx, `INSERT INTO temp.gwas_row (rsid, allele, trait, gene, p_value, mlog_p, effect, risk_af, accession)
			VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)`)
		if err != nil {
			return err
		}
		defer func() { _ = row.Close() }()
		study, err := tx.PrepareContext(ctx, `INSERT OR IGNORE INTO gwas_study (accession, pubmed, author, journal, date, title)
			VALUES (?, ?, ?, ?, ?, ?)`)
		if err != nil {
			return err
		}
		defer func() { _ = study.Close() }()
		version, err := each(func(a *gwas.Association) error {
			var af any
			if a.HasRiskAF {
				af = a.RiskAF
			}
			if _, err := study.ExecContext(ctx, a.Accession, a.PubMed, a.Author, a.Journal, a.Date, a.Study); err != nil {
				return err
			}
			_, err := row.ExecContext(ctx, a.RSID, a.Allele, a.Trait, a.Gene, a.PValue, a.MLogP, a.Effect, af, a.Accession)
			return err
		})
		if err != nil {
			return err
		}
		res, err := tx.ExecContext(ctx, `INSERT INTO gwas_association
			(rsid, allele, trait, gene, p_value, mlog_p, effect, risk_af, accession, studies)
			SELECT r.rsid, r.allele, r.trait, r.gene, r.p_value, r.mlog_p, r.effect, r.risk_af, r.accession, c.studies
			FROM (SELECT *, ROW_NUMBER() OVER (PARTITION BY rsid, allele, trait ORDER BY mlog_p DESC, accession) AS rank
			      FROM temp.gwas_row) r
			JOIN (SELECT rsid, allele, trait, COUNT(DISTINCT accession) AS studies
			      FROM temp.gwas_row GROUP BY rsid, allele, trait) c
			  ON c.rsid = r.rsid AND c.allele = r.allele AND c.trait = r.trait
			WHERE r.rank = 1`)
		if err != nil {
			return fmt.Errorf("merging associations: %w", err)
		}
		merged, err := res.RowsAffected()
		if err != nil {
			return err
		}
		n = int(merged)
		if _, err := tx.ExecContext(ctx, "DROP TABLE temp.gwas_row"); err != nil {
			return err
		}
		src.Name, src.Records = SourceGWAS, n
		if version != "" {
			src.Version = version
		}
		if err := setSource(ctx, tx, src); err != nil {
			return err
		}
		return bump(ctx, tx)
	})
	if err != nil {
		return 0, err
	}
	return n, nil
}

// GWASForGenome returns the merged GWAS Catalog associations at rsIDs present
// in the genome, with the details of their strongest study.
func (db *DB) GWASForGenome(ctx context.Context) ([]gwas.Association, error) {
	rows, err := db.sql.QueryContext(ctx, `SELECT a.rsid, a.allele, a.trait, a.gene, a.p_value, a.mlog_p, a.effect, a.risk_af,
		a.accession, a.studies, s.pubmed, s.author, s.journal, s.date, s.title
		FROM gwas_association a
		JOIN genome g ON g.rsid = a.rsid
		JOIN gwas_study s ON s.accession = a.accession
		ORDER BY a.rsid, a.allele, a.trait`)
	if err != nil {
		return nil, err
	}
	defer func() { _ = rows.Close() }()
	var out []gwas.Association
	for rows.Next() {
		var r gwas.Association
		var af sql.NullFloat64
		if err := rows.Scan(&r.RSID, &r.Allele, &r.Trait, &r.Gene, &r.PValue, &r.MLogP, &r.Effect, &af,
			&r.Accession, &r.Studies, &r.PubMed, &r.Author, &r.Journal, &r.Date, &r.Study); err != nil {
			return nil, err
		}
		r.RiskAF, r.HasRiskAF = af.Float64, af.Valid
		out = append(out, r)
	}
	return out, rows.Err()
}

// ClinVarForGenome returns the ClinVar records at rsIDs present in the genome.
func (db *DB) ClinVarForGenome(ctx context.Context) ([]clinvar.Record, error) {
	rows, err := db.sql.QueryContext(ctx, `SELECT c.variation_id, c.rsid, c.chrom, c.pos, c.ref, c.alt, c.genes, c.significance,
		c.class, c.review_status, c.stars, c.conditions, c.condition_ids, c.max_af
		FROM clinvar c JOIN genome g ON g.rsid = c.rsid ORDER BY c.rsid, c.variation_id`)
	if err != nil {
		return nil, err
	}
	defer func() { _ = rows.Close() }()
	var out []clinvar.Record
	for rows.Next() {
		var r clinvar.Record
		var genes, conds, condIDs, class string
		var af sql.NullFloat64
		if err := rows.Scan(&r.VariationID, &r.RSID, &r.Chrom, &r.Pos, &r.Ref, &r.Alt, &genes, &r.Significance,
			&class, &r.ReviewStatus, &r.Stars, &conds, &condIDs, &af); err != nil {
			return nil, err
		}
		r.Genes, r.Conditions, r.Class = fromJSON(genes), fromJSON(conds), clinvar.Class(class)
		r.ConditionIDs = fromJSON2(condIDs)
		r.MaxAF, r.HasAF = af.Float64, af.Valid
		out = append(out, r)
	}
	return out, rows.Err()
}

// ClinPGxForGenome returns the ClinPGx annotations at rsIDs present in the
// genome, with all their genotype rows.
func (db *DB) ClinPGxForGenome(ctx context.Context) ([]clinpgx.Annotation, error) {
	rows, err := db.sql.QueryContext(ctx, `SELECT a.id, a.rsid, a.gene, a.level, a.categories, a.drugs, a.phenotypes, a.url,
		p.genotype, p.text, p.function
		FROM pgx_annotation a JOIN genome g ON g.rsid = a.rsid JOIN pgx_genotype p ON p.annotation_id = a.id
		ORDER BY a.rsid, a.id, p.genotype`)
	if err != nil {
		return nil, err
	}
	defer func() { _ = rows.Close() }()
	var out []clinpgx.Annotation
	for rows.Next() {
		var a clinpgx.Annotation
		var cats, drugs, phen string
		var g clinpgx.Genotype
		if err := rows.Scan(&a.ID, &a.RSID, &a.Gene, &a.Level, &cats, &drugs, &phen, &a.URL, &g.Genotype, &g.Text, &g.Function); err != nil {
			return nil, err
		}
		if n := len(out); n > 0 && out[n-1].ID == a.ID {
			out[n-1].Genotypes = append(out[n-1].Genotypes, g)
			continue
		}
		a.Categories, a.Drugs, a.Phenotypes = fromJSON(cats), fromJSON(drugs), fromJSON(phen)
		a.Genotypes = []clinpgx.Genotype{g}
		out = append(out, a)
	}
	return out, rows.Err()
}

// IsBusy reports whether err means another process holds the write lock.
func IsBusy(err error) bool {
	return err != nil && (strings.Contains(err.Error(), "SQLITE_BUSY") || strings.Contains(err.Error(), "database is locked"))
}
