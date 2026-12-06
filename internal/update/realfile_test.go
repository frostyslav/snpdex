package update

import (
	"context"
	"os"
	"testing"
	"time"

	"github.com/frostyslav/snpdex/internal/store"
)

// TestRealFiles imports real releases when SNPDEX_CLINVAR_VCF and
// SNPDEX_CLINPGX_ZIP point to them. It is skipped otherwise.
func TestRealFiles(t *testing.T) {
	vcf, zip := os.Getenv("SNPDEX_CLINVAR_VCF"), os.Getenv("SNPDEX_CLINPGX_ZIP")
	if vcf == "" || zip == "" {
		t.Skip("set SNPDEX_CLINVAR_VCF and SNPDEX_CLINPGX_ZIP to run")
	}
	dir := t.TempDir()
	db, err := store.OpenDB(dir)
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = db.Close() }()
	start := time.Now()
	var last Progress
	if err := New(db, "test", dir).Run(context.Background(), Options{Sources: []string{store.SourceClinVar, store.SourceClinPGx}, Files: map[string]string{store.SourceClinVar: vcf, store.SourceClinPGx: zip}}, func(p Progress) { last = p }); err != nil {
		t.Fatal(err)
	}
	fi, _ := os.Stat(db.Path())
	t.Logf("imported %+v in %v; database %.1f MB", last.Done, time.Since(start).Round(time.Millisecond), float64(fi.Size())/1e6)
}
