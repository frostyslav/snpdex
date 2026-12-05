package clinvar

import (
	"compress/gzip"
	"os"
	"testing"
)

// TestRealRelease parses a downloaded ClinVar release when SNPDEX_CLINVAR_VCF
// points to one. It is skipped otherwise.
func TestRealRelease(t *testing.T) {
	path := os.Getenv("SNPDEX_CLINVAR_VCF")
	if path == "" {
		t.Skip("set SNPDEX_CLINVAR_VCF to a clinvar.vcf.gz to run")
	}
	f, err := os.Open(path)
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = f.Close() }()
	gz, err := gzip.NewReader(f)
	if err != nil {
		t.Fatal(err)
	}
	counts := map[Class]int{}
	h, c, err := Parse(gz, func(r *Record) error { counts[r.Class]++; return nil })
	if err != nil {
		t.Fatal(err)
	}
	t.Logf("header %+v, counts %+v, classes %v", h, c, counts)
	if c.Kept < 100000 || counts[Pathogenic] < 10000 {
		t.Errorf("suspiciously few records kept: %+v %v", c, counts)
	}
}
