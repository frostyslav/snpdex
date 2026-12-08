package store

import (
	"context"
	"os"
	"path/filepath"
	"strings"
	"sync"
	"testing"
	"time"

	"github.com/frostyslav/snpdex/internal/analysis"
	"github.com/frostyslav/snpdex/internal/catalog"
	"github.com/frostyslav/snpdex/internal/clingen"
	"github.com/frostyslav/snpdex/internal/clinpgx"
	"github.com/frostyslav/snpdex/internal/clinvar"
	"github.com/frostyslav/snpdex/internal/efo"
	"github.com/frostyslav/snpdex/internal/genome"
	"github.com/frostyslav/snpdex/internal/gwas"
	"github.com/frostyslav/snpdex/internal/medgen"
	"github.com/frostyslav/snpdex/internal/snpedia"
)

var ctx = context.Background()

func newStore(t *testing.T) *Store {
	t.Helper()
	// A space in the path, like macOS's "Application Support".
	s, err := Open(filepath.Join(t.TempDir(), "with space"))
	if err != nil {
		t.Fatal(err)
	}
	s.CheckInterval = 0
	t.Cleanup(func() { _ = s.Close() })
	return s
}

func saveGenome(t *testing.T, db *DB, rows string) {
	t.Helper()
	g, _, err := genome.Parse(strings.NewReader(rows))
	if err != nil {
		t.Fatal(err)
	}
	g.Meta = genome.Meta{Format: genome.Format23andMe, Build: "GRCh37", Source: "test.txt"}
	if err := db.SaveGenome(ctx, g); err != nil {
		t.Fatal(err)
	}
}

func clinvarRecords(recs ...clinvar.Record) func(func(*clinvar.Record) error) (string, error) {
	return func(add func(*clinvar.Record) error) (string, error) {
		for i := range recs {
			if err := add(&recs[i]); err != nil {
				return "", err
			}
		}
		return "2026-11-29", nil
	}
}

func hbb() clinvar.Record {
	return clinvar.Record{VariationID: 15333, RSID: "rs334", Chrom: "11", Pos: 5248232, Ref: "T", Alt: "A",
		Genes: []string{"HBB"}, Significance: "Pathogenic", Class: clinvar.Pathogenic, ReviewStatus: "reviewed by expert panel",
		Stars: 3, Conditions: []string{"Sickle cell anemia"}, MaxAF: 0.01, HasAF: true}
}

func hbbWithIDs() clinvar.Record {
	r := hbb()
	r.ConditionIDs = [][]string{{"MedGen:C0002895", "MONDO:MONDO:0011382"}}
	return r
}

func cyp() clinpgx.Annotation {
	return clinpgx.Annotation{ID: "1", RSID: "rs4244285", Gene: "CYP2C19", Level: "1A", Categories: []string{"Efficacy"},
		Drugs: []string{"clopidogrel"}, URL: "https://example/1",
		Genotypes: []clinpgx.Genotype{{Genotype: "AG", Text: "intermediate"}, {Genotype: "GG", Text: "normal"}}}
}

func TestFileIsPrivate(t *testing.T) {
	s := newStore(t)
	fi, err := os.Stat(s.DB.Path())
	if err != nil {
		t.Fatal(err)
	}
	if fi.Mode().Perm() != 0o600 {
		t.Errorf("database mode = %v, want 0600", fi.Mode().Perm())
	}
	di, _ := os.Stat(filepath.Dir(s.DB.Path()))
	if di.Mode().Perm() != 0o700 {
		t.Errorf("directory mode = %v, want 0700", di.Mode().Perm())
	}
}

func TestEmptySnapshot(t *testing.T) {
	snap := newStore(t).Snapshot(ctx)
	if snap.Err != nil || snap.Genome != nil || len(snap.Findings) != 0 {
		t.Errorf("snapshot = %+v", snap)
	}
}

func TestGenomeRoundTrip(t *testing.T) {
	s := newStore(t)
	saveGenome(t, s.DB, "rs1\t1\t100\tAG\nrs2\tX\t5\tC\nrs3\t2\t9\t--\n")
	g, err := s.DB.LoadGenome(ctx)
	if err != nil {
		t.Fatal(err)
	}
	if g.Len() != 3 || g.Meta.Source != "test.txt" || g.Meta.Build != "GRCh37" {
		t.Fatalf("genome = %+v", g)
	}
	if c, ok := g.Lookup("rs2"); !ok || c.Raw() != "CC" || c.Chrom != "X" || c.Pos != 5 {
		t.Errorf("rs2 = %+v", c)
	}
	// Saving again replaces the genome.
	saveGenome(t, s.DB, "rs9\t1\t1\tTT\n")
	if g, _ := s.DB.LoadGenome(ctx); g.Len() != 1 {
		t.Errorf("after replace: %d calls", g.Len())
	}
}

func TestSnapshotFollowsChanges(t *testing.T) {
	s := newStore(t)
	saveGenome(t, s.DB, "rs334\t11\t5248232\tAT\nrs4244285\t10\t96541616\tAG\n")
	if n := len(s.Snapshot(ctx).Findings); n != 0 {
		t.Fatalf("findings before data = %d", n)
	}
	if _, err := s.DB.ReplaceClinVar(ctx, SourceInfo{Version: "2026-11-29", URL: "u", UpdatedAt: time.Now()}, clinvarRecords(hbb())); err != nil {
		t.Fatal(err)
	}
	snap := s.Snapshot(ctx)
	if snap.Err != nil || len(snap.Findings) != 1 || snap.Findings[0].Zygosity != "heterozygous" {
		t.Fatalf("after ClinVar: %+v", snap.Findings)
	}
	if _, err := s.DB.ReplaceClinPGx(ctx, SourceInfo{Version: "2025-07-05", URL: "u", UpdatedAt: time.Now()}, []clinpgx.Annotation{cyp()}); err != nil {
		t.Fatal(err)
	}
	snap2 := s.Snapshot(ctx)
	if len(snap2.Findings) != 2 || snap2.Generation == snap.Generation {
		t.Fatalf("after ClinPGx: %d findings", len(snap2.Findings))
	}
	if f, ok := snap2.Finding("clinpgx:1"); !ok || f.Summary != "intermediate" || len(f.Others) != 1 {
		t.Errorf("clinpgx finding = %+v", f)
	}
	if len(snap2.Sources) != 2 || snap2.Sources[0].Name != SourceClinPGx || snap2.Sources[1].Records != 1 {
		t.Errorf("sources = %+v", snap2.Sources)
	}
	// Unchanged data keeps the same snapshot.
	if s.Snapshot(ctx) != snap2 {
		t.Error("snapshot rebuilt without changes")
	}
}

func TestReplaceIsAtomic(t *testing.T) {
	s := newStore(t)
	saveGenome(t, s.DB, "rs334\t11\t5248232\tAA\n")
	if _, err := s.DB.ReplaceClinVar(ctx, SourceInfo{UpdatedAt: time.Now()}, clinvarRecords(hbb())); err != nil {
		t.Fatal(err)
	}
	// A failed update leaves the previous data in place.
	boom := func(add func(*clinvar.Record) error) (string, error) {
		r := hbb()
		r.VariationID = 99
		if err := add(&r); err != nil {
			return "", err
		}
		return "", os.ErrDeadlineExceeded
	}
	if _, err := s.DB.ReplaceClinVar(ctx, SourceInfo{UpdatedAt: time.Now()}, boom); err == nil {
		t.Fatal("want the error back")
	}
	snap := s.Snapshot(ctx)
	if len(snap.Findings) != 1 || snap.Findings[0].ID != "clinvar:15333" {
		t.Errorf("findings after a failed update = %+v", snap.Findings)
	}
}

func TestSecondProcessSeesWrites(t *testing.T) {
	s := newStore(t)
	other, err := OpenDB(filepath.Dir(s.DB.Path()))
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = other.Close() }()
	saveGenome(t, other, "rs334\t11\t5248232\tAT\n")
	if _, err := other.ReplaceClinVar(ctx, SourceInfo{UpdatedAt: time.Now()}, clinvarRecords(hbb())); err != nil {
		t.Fatal(err)
	}
	if n := len(s.Snapshot(ctx).Findings); n != 1 {
		t.Errorf("findings seen by the first handle = %d", n)
	}
}

func TestConcurrentReadsDuringWrite(t *testing.T) {
	s := newStore(t)
	saveGenome(t, s.DB, "rs334\t11\t5248232\tAT\n")
	var wg sync.WaitGroup
	for i := 0; i < 4; i++ {
		wg.Add(1)
		go func() {
			defer wg.Done()
			for j := 0; j < 20; j++ {
				if snap := s.Snapshot(ctx); snap.Err != nil {
					t.Error(snap.Err)
					return
				}
			}
		}()
	}
	for j := 0; j < 5; j++ {
		if _, err := s.DB.ReplaceClinVar(ctx, SourceInfo{UpdatedAt: time.Now()}, clinvarRecords(hbb())); err != nil {
			t.Fatal(err)
		}
	}
	wg.Wait()
}

func gwasRecords(as ...gwas.Association) func(func(*gwas.Association) error) (string, error) {
	return func(add func(*gwas.Association) error) (string, error) {
		for i := range as {
			if err := add(&as[i]); err != nil {
				return "", err
			}
		}
		return "2026-11-18", nil
	}
}

func malaria() gwas.Association {
	return gwas.Association{RSID: "rs334", Gene: "HBB", Trait: "malaria", Allele: "A", PValue: "1E-20", MLogP: 20,
		Effect: "2.1 [1.5-2.7]", RiskAF: 0.05, HasRiskAF: true, PubMed: "1", Author: "Doe J", Journal: "Nature",
		Date: "2017-10-23", Study: "A study", Accession: "GCST1"}
}

func TestGWASRoundTrip(t *testing.T) {
	s := newStore(t)
	saveGenome(t, s.DB, "rs334\t11\t5248232\tAT\nrs4244285\t10\t96541616\tAG\n")
	other := malaria()
	other.RSID = "rs999" // not in the genome
	noAF := malaria()
	noAF.Trait, noAF.HasRiskAF, noAF.RiskAF = "anemia", false, 0
	n, err := s.DB.ReplaceGWAS(ctx, SourceInfo{URL: "u", UpdatedAt: time.Now()}, gwasRecords(malaria(), other, noAF))
	if err != nil || n != 3 { // three distinct associations
		t.Fatalf("n=%d err=%v", n, err)
	}
	snap := s.Snapshot(ctx)
	if snap.Err != nil || len(snap.Findings) != 2 || snap.Stats.GWAS != 2 {
		t.Fatalf("snapshot = %+v", snap)
	}
	var f *analysis.Finding
	for i := range snap.Findings {
		if snap.Findings[i].Summary == "malaria" {
			f = &snap.Findings[i]
		}
	}
	if f == nil || f.Source != "gwas" || f.RiskAllele != "A" || f.Copies != 1 || f.Studies != 1 || f.RiskAlleleAF == nil || *f.RiskAlleleAF != 0.05 ||
		f.Citation != "Doe J, Nature, 2017" || f.Chromosome != "11" {
		t.Errorf("finding = %+v", f)
	}
	if got, ok := snap.Finding(f.ID); !ok || got.RSID != "rs334" {
		t.Errorf("lookup by ID %q failed", f.ID)
	}
	if len(snap.Sources) != 1 || snap.Sources[0].Name != SourceGWAS || snap.Sources[0].Records != 3 || snap.Sources[0].Version != "2026-11-18" {
		t.Errorf("sources = %+v", snap.Sources)
	}
}

// The catalog lists an association once per study. The strongest one is
// shown, with the number of distinct studies; other alleles and traits stay
// separate, and a trait written in another case counts as the same trait.
func TestGWASMergesStudies(t *testing.T) {
	s := newStore(t)
	saveGenome(t, s.DB, "rs334\t11\t5248232\tAT\n")
	weaker := malaria()
	weaker.Accession, weaker.PValue, weaker.MLogP, weaker.PubMed, weaker.Trait = "GCST2", "5E-9", 8.3, "2", "Malaria"
	stronger := malaria()
	stronger.Accession, stronger.PValue, stronger.MLogP, stronger.PubMed = "GCST3", "1E-30", 30, "3"
	again := stronger // the same study listing the variant twice counts once
	otherTrait := malaria()
	otherTrait.Trait = "height"
	otherAllele := malaria()
	otherAllele.Allele = "T" // the genome has no T
	n, err := s.DB.ReplaceGWAS(ctx, SourceInfo{UpdatedAt: time.Now()}, gwasRecords(malaria(), weaker, stronger, again, otherTrait, otherAllele))
	if err != nil || n != 3 {
		t.Fatalf("stored %d merged associations, err %v; want 3", n, err)
	}
	got, err := s.DB.GWASForGenome(ctx)
	if err != nil {
		t.Fatal(err)
	}
	if len(got) != 3 { // malaria (merged), height, and the T allele: the genome is only filtered by rsID
		t.Fatalf("got %d: %+v", len(got), got)
	}
	var m *gwas.Association
	for i := range got {
		if got[i].Trait == "malaria" && got[i].Allele == "A" {
			m = &got[i]
		}
	}
	if m == nil || m.Studies != 3 || m.PubMed != "3" || m.PValue != "1E-30" || m.Accession != "GCST3" || m.Study != "A study" || m.Author != "Doe J" {
		t.Errorf("merged = %+v", m)
	}
	// The merge happens at import: the table holds one row per association.
	var rows int
	if err := s.DB.sql.QueryRowContext(ctx, "SELECT COUNT(*) FROM gwas_association").Scan(&rows); err != nil || rows != 3 {
		t.Errorf("stored rows = %d, err %v", rows, err)
	}
}

// dropVersion2 undoes the schema changes of migration 2.
const dropVersion2 = `DROP TABLE trait_category; DROP TABLE inheritance; DROP TABLE clingen_validity;
	ALTER TABLE clinvar DROP COLUMN condition_ids;`

// dropVersion3 undoes the schema changes of migration 3.
const dropVersion3 = `DROP TABLE snpedia_genotype;`

// A database written before GWAS support has schema version 1 and keeps its
// data when opened.
func TestMigratesFromVersion1(t *testing.T) {
	dir := t.TempDir()
	db, err := OpenDB(dir)
	if err != nil {
		t.Fatal(err)
	}
	saveGenome(t, db, "rs334\t11\t5248232\tAT\n")
	if _, err := db.sql.ExecContext(ctx, "DROP TABLE gwas_association; DROP TABLE gwas_study; "+dropVersion3+dropVersion2+" PRAGMA user_version = 1"); err != nil {
		t.Fatal(err)
	}
	_ = db.Close()

	db, err = OpenDB(dir)
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = db.Close() }()
	var v int
	if err := db.sql.QueryRowContext(ctx, "PRAGMA user_version").Scan(&v); err != nil || v != schemaVersion {
		t.Errorf("user_version = %d, err %v; want %d", v, err, schemaVersion)
	}
	if g, err := db.LoadGenome(ctx); err != nil || g.Len() != 1 {
		t.Errorf("genome after migration: %v, %v", g, err)
	}
	if _, err := db.ReplaceGWAS(ctx, SourceInfo{UpdatedAt: time.Now()}, gwasRecords(malaria())); err != nil {
		t.Errorf("GWAS table missing after migration: %v", err)
	}
}

// A database written before the catalogue selection keeps its ClinVar
// records, now without condition IDs.
func TestMigratesFromVersion2(t *testing.T) {
	dir := t.TempDir()
	db, err := OpenDB(dir)
	if err != nil {
		t.Fatal(err)
	}
	saveGenome(t, db, "rs334\t11\t5248232\tAT\n")
	if _, err := db.ReplaceClinVar(ctx, SourceInfo{UpdatedAt: time.Now()}, clinvarRecords(hbbWithIDs())); err != nil {
		t.Fatal(err)
	}
	if _, err := db.sql.ExecContext(ctx, dropVersion3+dropVersion2+" PRAGMA user_version = 2"); err != nil {
		t.Fatal(err)
	}
	_ = db.Close()
	db, err = OpenDB(dir)
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = db.Close() }()
	recs, err := db.ClinVarForGenome(ctx)
	if err != nil || len(recs) != 1 || len(recs[0].ConditionIDs) != 0 {
		t.Errorf("records after migration: %+v, %v", recs, err)
	}
	if _, err := db.Inheritance(ctx); err != nil {
		t.Errorf("inheritance table missing after migration: %v", err)
	}
}

func TestRefusesNewerSchema(t *testing.T) {
	dir := t.TempDir()
	db, err := OpenDB(dir)
	if err != nil {
		t.Fatal(err)
	}
	if _, err := db.sql.ExecContext(ctx, "PRAGMA user_version = 99"); err != nil {
		t.Fatal(err)
	}
	_ = db.Close()
	if _, err := OpenDB(dir); err == nil {
		t.Error("want an error for a database from a newer snpdex")
	}
}

func TestCatalogSelection(t *testing.T) {
	db := newStore(t).DB
	got, err := db.SelectedCatalogs(ctx)
	if err != nil || strings.Join(got, ",") != strings.Join(catalog.Defaults(), ",") {
		t.Fatalf("before any choice: %v, %v; want the defaults", got, err)
	}
	// Saved in download order, without duplicates.
	if err := db.SaveSelectedCatalogs(ctx, []string{catalog.GWAS, catalog.ClinVar, catalog.GWAS}); err != nil {
		t.Fatal(err)
	}
	if got, _ := db.SelectedCatalogs(ctx); strings.Join(got, ",") != "clinvar,gwas" {
		t.Errorf("selected = %v", got)
	}
	// Choosing nothing is a choice.
	if err := db.SaveSelectedCatalogs(ctx, nil); err != nil {
		t.Fatal(err)
	}
	if got, _ := db.SelectedCatalogs(ctx); len(got) != 0 {
		t.Errorf("selected = %v, want none", got)
	}
	if err := db.SaveSelectedCatalogs(ctx, []string{"nope"}); err == nil {
		t.Error("want an error for an unknown catalogue")
	}
	// The selection is not data: it must not make the findings rebuild.
	before, _ := db.Generation(ctx)
	_ = db.SaveSelectedCatalogs(ctx, []string{catalog.ClinVar})
	if after, _ := db.Generation(ctx); after != before {
		t.Errorf("generation changed from %d to %d", before, after)
	}
}

func TestEnrichmentCatalogues(t *testing.T) {
	s := newStore(t)
	saveGenome(t, s.DB, "rs334\t11\t5248232\tAT\n")
	src := SourceInfo{UpdatedAt: time.Now()}
	if _, err := s.DB.ReplaceClinVar(ctx, src, clinvarRecords(hbbWithIDs())); err != nil {
		t.Fatal(err)
	}
	if n, err := s.DB.ReplaceInheritance(ctx, src, []medgen.Inheritance{{CUI: "C0002895", Mode: medgen.AutosomalRecessive}}); err != nil || n != 1 {
		t.Fatalf("inheritance: %d, %v", n, err)
	}
	cur := clingen.Curation{Gene: "HBB", MondoID: "MONDO:0011382", Disease: "sickle cell disease", MOI: medgen.AutosomalRecessive, Classification: "Definitive"}
	if _, err := s.DB.ReplaceClinGen(ctx, src, []clingen.Curation{cur}); err != nil {
		t.Fatal(err)
	}
	if _, err := s.DB.ReplaceGWAS(ctx, src, gwasRecords(malaria())); err != nil {
		t.Fatal(err)
	}
	if _, err := s.DB.ReplaceTraitCategories(ctx, src, []efo.Mapping{{Trait: "malaria", Category: "Infectious disease"}}); err != nil {
		t.Fatal(err)
	}
	snap := s.Snapshot(ctx)
	if snap.Err != nil {
		t.Fatal(snap.Err)
	}
	var sawClinVar, sawGWAS bool
	for _, f := range snap.Findings {
		switch f.Source {
		case analysis.SourceClinVar:
			sawClinVar = true
			if strings.Join(f.Inheritance, ",") != "Autosomal recessive" || f.Implication != analysis.ImplCarrier ||
				len(f.Validity) != 1 || f.Validity[0].Classification != "Definitive" {
				t.Errorf("clinvar finding = %+v", f)
			}
		case analysis.SourceGWAS:
			sawGWAS = true
			if strings.Join(f.TraitCategories, ",") != "Infectious disease" {
				t.Errorf("gwas finding categories = %v", f.TraitCategories)
			}
		}
	}
	if !sawClinVar || !sawGWAS {
		t.Fatalf("findings = %+v", snap.Findings)
	}
	if got := snap.Stats.TraitCategories; len(got) != 1 || got[0].Name != "Infectious disease" || got[0].Count != 1 {
		t.Errorf("category counts = %+v", got)
	}
	// A new import replaces the old rows.
	if _, err := s.DB.ReplaceInheritance(ctx, src, []medgen.Inheritance{{CUI: "C0000001", Mode: medgen.AutosomalDominant}}); err != nil {
		t.Fatal(err)
	}
	m, _ := s.DB.Inheritance(ctx)
	if len(m) != 1 || m["C0000001"][0] != medgen.AutosomalDominant {
		t.Errorf("inheritance after replace = %v", m)
	}
}

// A database written before SNPedia support has schema version 3.
func TestMigratesFromVersion3(t *testing.T) {
	dir := t.TempDir()
	db, err := OpenDB(dir)
	if err != nil {
		t.Fatal(err)
	}
	saveGenome(t, db, "rs334\t11\t5248232\tAT\n")
	if _, err := db.sql.ExecContext(ctx, dropVersion3+" PRAGMA user_version = 3"); err != nil {
		t.Fatal(err)
	}
	_ = db.Close()
	db, err = OpenDB(dir)
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = db.Close() }()
	if g, err := db.LoadGenome(ctx); err != nil || g.Len() != 1 {
		t.Errorf("genome after migration: %v, %v", g, err)
	}
	if _, err := db.ReplaceSNPedia(ctx, SourceInfo{UpdatedAt: time.Now()}, nil); err != nil {
		t.Errorf("SNPedia table missing after migration: %v", err)
	}
}

func TestSNPediaRoundTrip(t *testing.T) {
	db, err := OpenDB(t.TempDir())
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = db.Close() }()
	saveGenome(t, db, "rs334\t11\t5248232\tAT\nrs1\t1\t1\tAA\n")
	gs := []snpedia.Genotype{
		{RSID: "rs334", A1: "A", A2: "T", Magnitude: 3, Repute: "Bad", Summary: "sickle cell trait", Gene: "HBB", Orientation: "plus"},
		{RSID: "rs334", A1: "T", A2: "T", Magnitude: 6.5, Repute: "Bad", Summary: "sickle cell disease", Gene: "HBB", Orientation: "plus"},
		{RSID: "rs999", A1: "C", A2: "C", Magnitude: 1}, // not in the genome
	}
	n, err := db.ReplaceSNPedia(ctx, SourceInfo{Version: "2026-05-20", URL: "u", UpdatedAt: time.Now()}, gs)
	if err != nil || n != 3 {
		t.Fatalf("n = %d, err %v", n, err)
	}
	got, err := db.SNPediaForGenome(ctx)
	if err != nil || len(got) != 2 || got[0] != gs[0] || got[1] != gs[1] {
		t.Errorf("for genome = %+v, %v", got, err)
	}
	srcs, _ := db.Sources(ctx)
	if len(srcs) != 1 || srcs[0].Name != SourceSNPedia || srcs[0].Records != 3 || srcs[0].Version != "2026-05-20" {
		t.Errorf("sources = %+v", srcs)
	}
	// A second import replaces the first.
	if n, err := db.ReplaceSNPedia(ctx, SourceInfo{UpdatedAt: time.Now()}, gs[:1]); err != nil || n != 1 {
		t.Fatalf("n = %d, err %v", n, err)
	}
	if got, _ := db.SNPediaForGenome(ctx); len(got) != 1 {
		t.Errorf("after replace = %+v", got)
	}
}
