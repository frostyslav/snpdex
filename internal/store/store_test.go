package store

import (
	"context"
	"os"
	"path/filepath"
	"strings"
	"sync"
	"testing"
	"time"

	"github.com/frostyslav/snpdex/internal/clinpgx"
	"github.com/frostyslav/snpdex/internal/clinvar"
	"github.com/frostyslav/snpdex/internal/genome"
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
