package store

import (
	"context"
	"database/sql"
	"encoding/json"
	"errors"

	"github.com/frostyslav/snpdex/internal/catalog"
	"github.com/frostyslav/snpdex/internal/clingen"
	"github.com/frostyslav/snpdex/internal/efo"
	"github.com/frostyslav/snpdex/internal/medgen"
	"github.com/frostyslav/snpdex/internal/snpedia"
)

// SelectedCatalogs returns the IDs of the catalogues the user chose to
// download, in download order. Until the user chooses, it returns the default
// selection.
func (db *DB) SelectedCatalogs(ctx context.Context) ([]string, error) {
	var raw string
	err := db.sql.QueryRowContext(ctx, "SELECT value FROM meta WHERE key = 'catalogs'").Scan(&raw)
	if errors.Is(err, sql.ErrNoRows) {
		return catalog.Defaults(), nil
	}
	if err != nil {
		return nil, err
	}
	var ids []string
	if err := json.Unmarshal([]byte(raw), &ids); err != nil {
		return catalog.Defaults(), nil // damaged setting: fall back rather than fail every update
	}
	// A catalogue this version does not know, from a newer snpdex, is ignored.
	var known []string
	for _, id := range ids {
		if _, ok := catalog.ByID(id); ok {
			known = append(known, id)
		}
	}
	return catalog.Normalize(known)
}

// SaveSelectedCatalogs stores the catalogues to download. It does not change
// the findings, so it leaves the generation alone.
func (db *DB) SaveSelectedCatalogs(ctx context.Context, ids []string) error {
	ids, err := catalog.Normalize(ids)
	if err != nil {
		return err
	}
	if ids == nil {
		ids = []string{}
	}
	b, _ := json.Marshal(ids) // marshaling a []string cannot fail
	_, err = db.sql.ExecContext(ctx, `INSERT INTO meta (key, value) VALUES ('catalogs', ?)
		ON CONFLICT (key) DO UPDATE SET value = excluded.value`, string(b))
	return err
}

// replaceRows runs deleteQuery, then inserts rows with insertQuery, in one
// transaction, and records the source under name. Both queries must be
// constants.
func (db *DB) replaceRows(ctx context.Context, deleteQuery, insertQuery string, src SourceInfo, name string, rows [][]any) (int, error) {
	err := db.tx(ctx, func(tx *sql.Tx) error {
		if _, err := tx.ExecContext(ctx, deleteQuery); err != nil {
			return err
		}
		stmt, err := tx.PrepareContext(ctx, insertQuery)
		if err != nil {
			return err
		}
		defer func() { _ = stmt.Close() }()
		for _, r := range rows {
			if _, err := stmt.ExecContext(ctx, r...); err != nil {
				return err
			}
		}
		src.Name, src.Records = name, len(rows)
		if err := setSource(ctx, tx, src); err != nil {
			return err
		}
		return bump(ctx, tx)
	})
	if err != nil {
		return 0, err
	}
	return len(rows), nil
}

// ReplaceTraitCategories replaces the GWAS trait categories.
func (db *DB) ReplaceTraitCategories(ctx context.Context, src SourceInfo, ms []efo.Mapping) (int, error) {
	rows := make([][]any, len(ms))
	for i, m := range ms {
		rows[i] = []any{m.Trait, m.Category}
	}
	return db.replaceRows(ctx, "DELETE FROM trait_category",
		"INSERT OR IGNORE INTO trait_category (trait, category) VALUES (?, ?)", src, SourceEFO, rows)
}

// TraitCategories returns the categories of each trait, keyed by the trait in
// lowercase.
func (db *DB) TraitCategories(ctx context.Context) (map[string][]string, error) {
	rows, err := db.sql.QueryContext(ctx, "SELECT lower(trait), category FROM trait_category ORDER BY trait, category")
	if err != nil {
		return nil, err
	}
	defer func() { _ = rows.Close() }()
	out := map[string][]string{}
	for rows.Next() {
		var trait, cat string
		if err := rows.Scan(&trait, &cat); err != nil {
			return nil, err
		}
		out[trait] = append(out[trait], cat)
	}
	return out, rows.Err()
}

// ReplaceInheritance replaces the condition inheritance modes.
func (db *DB) ReplaceInheritance(ctx context.Context, src SourceInfo, ins []medgen.Inheritance) (int, error) {
	rows := make([][]any, len(ins))
	for i, in := range ins {
		rows[i] = []any{in.CUI, in.Mode}
	}
	return db.replaceRows(ctx, "DELETE FROM inheritance",
		"INSERT OR IGNORE INTO inheritance (cui, mode) VALUES (?, ?)", src, SourceMedGen, rows)
}

// Inheritance returns the inheritance modes of each condition, keyed by its
// MedGen concept ID.
func (db *DB) Inheritance(ctx context.Context) (map[string][]string, error) {
	rows, err := db.sql.QueryContext(ctx, "SELECT cui, mode FROM inheritance ORDER BY cui, mode")
	if err != nil {
		return nil, err
	}
	defer func() { _ = rows.Close() }()
	out := map[string][]string{}
	for rows.Next() {
		var cui, mode string
		if err := rows.Scan(&cui, &mode); err != nil {
			return nil, err
		}
		out[cui] = append(out[cui], mode)
	}
	return out, rows.Err()
}

// ReplaceClinGen replaces the ClinGen gene-disease validity curations. A gene
// and disease that appear twice keep the last row.
func (db *DB) ReplaceClinGen(ctx context.Context, src SourceInfo, cs []clingen.Curation) (int, error) {
	rows := make([][]any, len(cs))
	for i, c := range cs {
		rows[i] = []any{c.Gene, c.MondoID, c.Disease, c.MOI, c.Classification, c.URL, c.Date}
	}
	return db.replaceRows(ctx, "DELETE FROM clingen_validity",
		`INSERT OR REPLACE INTO clingen_validity (gene, mondo, disease, moi, classification, url, date)
		VALUES (?, ?, ?, ?, ?, ?, ?)`, src, SourceClinGen, rows)
}

// ClinGen returns the curations keyed by clingen.Key(gene, mondo).
func (db *DB) ClinGen(ctx context.Context) (map[string]clingen.Curation, error) {
	rows, err := db.sql.QueryContext(ctx, "SELECT gene, mondo, disease, moi, classification, url, date FROM clingen_validity")
	if err != nil {
		return nil, err
	}
	defer func() { _ = rows.Close() }()
	out := map[string]clingen.Curation{}
	for rows.Next() {
		var c clingen.Curation
		if err := rows.Scan(&c.Gene, &c.MondoID, &c.Disease, &c.MOI, &c.Classification, &c.URL, &c.Date); err != nil {
			return nil, err
		}
		out[clingen.Key(c.Gene, c.MondoID)] = c
	}
	return out, rows.Err()
}

// ReplaceSNPedia replaces the SNPedia genotype ratings. A genotype that
// appears twice keeps the last row.
func (db *DB) ReplaceSNPedia(ctx context.Context, src SourceInfo, gs []snpedia.Genotype) (int, error) {
	rows := make([][]any, len(gs))
	for i, g := range gs {
		rows[i] = []any{g.RSID, g.A1, g.A2, g.Magnitude, g.Repute, g.Summary, g.Gene, g.Orientation}
	}
	return db.replaceRows(ctx, "DELETE FROM snpedia_genotype",
		`INSERT OR REPLACE INTO snpedia_genotype (rsid, allele1, allele2, magnitude, repute, summary, gene, orientation)
		VALUES (?, ?, ?, ?, ?, ?, ?, ?)`, src, SourceSNPedia, rows)
}

// SNPediaForGenome returns the SNPedia genotype ratings at rsIDs present in
// the genome.
func (db *DB) SNPediaForGenome(ctx context.Context) ([]snpedia.Genotype, error) {
	rows, err := db.sql.QueryContext(ctx, `SELECT s.rsid, s.allele1, s.allele2, s.magnitude, s.repute, s.summary, s.gene, s.orientation
		FROM snpedia_genotype s JOIN genome g ON g.rsid = s.rsid ORDER BY s.rsid, s.allele1, s.allele2`)
	if err != nil {
		return nil, err
	}
	defer func() { _ = rows.Close() }()
	var out []snpedia.Genotype
	for rows.Next() {
		var g snpedia.Genotype
		if err := rows.Scan(&g.RSID, &g.A1, &g.A2, &g.Magnitude, &g.Repute, &g.Summary, &g.Gene, &g.Orientation); err != nil {
			return nil, err
		}
		out = append(out, g)
	}
	return out, rows.Err()
}
