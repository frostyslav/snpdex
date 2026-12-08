package snpedia

import (
	"os"
	"testing"
	"time"
)

// TestRealFile reads a real cache when SNPDEX_SNPEDIA_DB points to the
// unzipped snpedia.sqlite. It is skipped otherwise.
func TestRealFile(t *testing.T) {
	path := os.Getenv("SNPDEX_SNPEDIA_DB")
	if path == "" {
		t.Skip("set SNPDEX_SNPEDIA_DB to run")
	}
	start := time.Now()
	n, minus, plus, none := 0, 0, 0, 0
	rel, err := ReadDB(path, func(g *Genotype) error {
		n++
		switch g.Orientation {
		case OrientationMinus:
			minus++
		case OrientationPlus:
			plus++
		default:
			none++
		}
		if g.Magnitude <= 0 || len(g.Summary) > MaxSummary+len("…") {
			t.Errorf("bad genotype %+v", g)
		}
		return nil
	})
	if err != nil {
		t.Fatal(err)
	}
	if n < 5000 {
		t.Errorf("only %d genotypes kept", n)
	}
	t.Logf("%d genotypes (%d minus, %d plus, %d no orientation), release %s, in %v", n, minus, plus, none, rel.Version,
		time.Since(start).Round(time.Millisecond))
}
