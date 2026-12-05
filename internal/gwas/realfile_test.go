package gwas

import (
	"os"
	"testing"
	"time"
)

// TestRealFile parses a real release when SNPDEX_GWAS_ZIP points to
// gwas-catalog-associations_ontology-annotated-full.zip. It is skipped
// otherwise.
func TestRealFile(t *testing.T) {
	path := os.Getenv("SNPDEX_GWAS_ZIP")
	if path == "" {
		t.Skip("set SNPDEX_GWAS_ZIP to run")
	}
	f, err := os.Open(path)
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = f.Close() }()
	fi, err := f.Stat()
	if err != nil {
		t.Fatal(err)
	}
	start := time.Now()
	rel, err := ReadZip(f, fi.Size(), func(*Association) error { return nil })
	if err != nil {
		t.Fatal(err)
	}
	if rel.Kept < 100000 {
		t.Errorf("only %d rows kept from %d", rel.Kept, rel.Rows)
	}
	t.Logf("%d rows, %d skipped, %d kept, release %s, in %v", rel.Rows, rel.Skipped, rel.Kept, rel.Created,
		time.Since(start).Round(time.Millisecond))
}
