package catalog

import (
	"slices"
	"strings"
	"testing"
)

func TestRegistryIsConsistent(t *testing.T) {
	seen := map[string]bool{}
	for i, c := range All {
		if seen[c.ID] || c.ID == "" || c.Name == "" || c.URL == "" || c.License == "" || c.SizeMB <= 0 {
			t.Errorf("bad entry %+v", c)
		}
		seen[c.ID] = true
		for _, r := range c.Requires {
			// A required catalogue must come earlier, so it is downloaded first.
			if j := slices.Index(IDs(), r); j < 0 || j >= i {
				t.Errorf("%s requires %s, which is not listed before it", c.ID, r)
			}
		}
	}
	if got := strings.Join(Defaults(), ","); got != "clinvar,clinpgx,gwas,efo,medgen" {
		t.Errorf("defaults = %s", got)
	}
}

func TestNormalizeAndRequires(t *testing.T) {
	got, err := Normalize([]string{"gwas", "clinvar", "gwas"})
	if err != nil || strings.Join(got, ",") != "clinvar,gwas" {
		t.Errorf("normalize = %v, %v", got, err)
	}
	if _, err := Normalize([]string{"x"}); err == nil {
		t.Error("want an error for an unknown ID")
	}
	none := func(string) bool { return false }
	if err := CheckRequires([]string{"efo"}, none); err == nil {
		t.Error("efo without gwas should fail")
	}
	if err := CheckRequires([]string{"efo", "gwas"}, none); err != nil {
		t.Error(err)
	}
	if err := CheckRequires([]string{"efo"}, func(id string) bool { return id == "gwas" }); err != nil {
		t.Errorf("a downloaded partner is enough: %v", err)
	}
}

// The SNPedia download is a third-party file: it must name one commit and
// have a checksum, and it must stay off until the user selects it.
func TestSNPediaIsPinnedAndOptional(t *testing.T) {
	c, ok := ByID(SNPedia)
	if !ok || c.Default || len(c.Requires) != 0 || c.URL != SNPediaURL {
		t.Fatalf("catalogue = %+v, %v", c, ok)
	}
	if !strings.Contains(SNPediaURL, "/resolve/") || strings.Contains(SNPediaURL, "/resolve/main/") {
		t.Errorf("the URL must name a commit, not a branch: %s", SNPediaURL)
	}
	if len(SNPediaSHA256) != 64 {
		t.Errorf("checksum = %q", SNPediaSHA256)
	}
}
