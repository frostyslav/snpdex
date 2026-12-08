// Package catalog lists the reference data catalogues snpdex can download.
//
// A catalogue is one downloadable data set. This package only describes them:
// the importers live in internal/update, and the tables in internal/store. To
// add a catalogue, add an entry to All here, an importer to internal/update
// and the tables it fills to internal/store.
package catalog

import (
	"fmt"
	"slices"
	"strings"
)

// Catalogue IDs. They are also the source names in the database and in
// findings.
const (
	ClinVar = "clinvar"
	ClinPGx = "clinpgx"
	GWAS    = "gwas"
	EFO     = "efo"
	MedGen  = "medgen"
	ClinGen = "clingen"
	SNPedia = "snpedia"
)

// Catalog describes one catalogue.
type Catalog struct {
	ID          string `json:"id"`
	Name        string `json:"name"`
	Description string `json:"description"`
	License     string `json:"license"`
	Link        string `json:"link"`
	URL         string `json:"url"` // default download location
	SizeMB      int    `json:"size_mb"`
	// Default is true when the catalogue is selected until the user chooses
	// otherwise.
	Default bool `json:"default"`
	// Requires lists catalogues whose findings this one adds detail to. It has
	// no use without them.
	Requires []string `json:"requires,omitempty"`
}

// All lists every catalogue in download order. A catalogue comes after the
// ones it requires.
var All = []Catalog{
	{
		ID:          ClinVar,
		Name:        "ClinVar",
		Description: "Variants classified as pathogenic, risk factors, drug responses or protective (GRCh37 release).",
		License:     "NCBI, no restrictions",
		Link:        "https://www.ncbi.nlm.nih.gov/clinvar/",
		URL:         "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz",
		SizeMB:      200,
		Default:     true,
	},
	{
		ID:          ClinPGx,
		Name:        "ClinPGx",
		Description: "What a genotype means for drug response, with the level of evidence.",
		License:     "CC BY-SA 4.0, not for sale",
		Link:        "https://www.clinpgx.org/",
		URL:         "https://api.clinpgx.org/v1/download/file/data/clinicalAnnotations.zip",
		SizeMB:      2,
		Default:     true,
	},
	{
		ID:          GWAS,
		Name:        "GWAS Catalog",
		Description: "Variants linked to traits and diseases in genome-wide association studies.",
		License:     "EMBL-EBI terms of use",
		Link:        "https://www.ebi.ac.uk/gwas/",
		URL:         "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations_ontology-annotated-full.zip",
		SizeMB:      75,
		Default:     true,
	},
	{
		ID:          EFO,
		Name:        "GWAS trait categories",
		Description: "Groups every GWAS trait under a category such as Cancer or Lipid measurement, so the Traits tab can be filtered.",
		License:     "EMBL-EBI terms of use",
		Link:        "https://www.ebi.ac.uk/gwas/docs/file-downloads",
		URL:         "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-efo-trait-mappings.tsv",
		SizeMB:      20,
		Default:     true,
		Requires:    []string{GWAS},
	},
	{
		ID:          MedGen,
		Name:        "MedGen inheritance",
		Description: "How each condition is inherited, so that one copy of a variant reads as \"carrier\" or \"may be affected\" instead of a general warning.",
		License:     "NCBI, public data",
		Link:        "https://www.ncbi.nlm.nih.gov/medgen/",
		URL:         "https://ftp.ncbi.nlm.nih.gov/pub/medgen/MGREL.RRF.gz",
		SizeMB:      18,
		Default:     true,
		Requires:    []string{ClinVar},
	},
	{
		ID:          ClinGen,
		Name:        "ClinGen gene-disease validity",
		Description: "Whether the link between a gene and a disease is definitive, moderate, limited or disputed.",
		License:     "CC0, attribution requested",
		Link:        "https://clinicalgenome.org/",
		URL:         "https://search.clinicalgenome.org/kb/gene-validity/download",
		SizeMB:      2,
		Requires:    []string{ClinVar},
	},
	{
		ID:          SNPedia,
		Name:        "SNPedia genotype ratings",
		Description: "SNPedia's community-written rating of what a genotype means (magnitude, good or bad, a summary). Not a clinical classification; only ratings that do not come from ClinVar are kept.",
		License:     "CC BY-NC-SA 3.0, not for commercial use",
		Link:        "https://www.snpedia.com/",
		URL:         SNPediaURL,
		SizeMB:      27,
	},
}

// SNPediaURL is where the SNPedia cache is downloaded from. SNPedia has no
// official data dump; this is a third-party scrape (genomics-commons/snpedia
// on Hugging Face). The address names one commit, so the file cannot change
// without a new snpdex release; update verifies it against SNPediaSHA256.
const (
	SNPediaURL    = "https://huggingface.co/datasets/genomics-commons/snpedia/resolve/69a745401a0d63acb71fc759b9e79f6d5da79dd9/snpedia.sqlite.gz"
	SNPediaSHA256 = "bd940b624143d03427baf9b2572da07257631bd6fb8b584b5ed0961f07cad104"
)

// ByID returns the catalogue with the given ID.
func ByID(id string) (Catalog, bool) {
	for _, c := range All {
		if c.ID == id {
			return c, true
		}
	}
	return Catalog{}, false
}

// IDs lists the IDs of all catalogues, in download order.
func IDs() []string {
	out := make([]string, len(All))
	for i, c := range All {
		out[i] = c.ID
	}
	return out
}

// Defaults lists the IDs selected until the user chooses otherwise.
func Defaults() []string {
	var out []string
	for _, c := range All {
		if c.Default {
			out = append(out, c.ID)
		}
	}
	return out
}

// Normalize checks that every ID is known and returns them without
// duplicates, in download order.
func Normalize(ids []string) ([]string, error) {
	for _, id := range ids {
		if _, ok := ByID(id); !ok {
			return nil, fmt.Errorf("unknown catalogue %q (want one of %s)", id, strings.Join(IDs(), ", "))
		}
	}
	var out []string
	for _, c := range All {
		if slices.Contains(ids, c.ID) {
			out = append(out, c.ID)
		}
	}
	return out, nil
}

// CheckRequires reports a selected catalogue whose required catalogues are
// neither selected nor already downloaded (have returns true).
func CheckRequires(selected []string, have func(id string) bool) error {
	for _, id := range selected {
		c, _ := ByID(id)
		for _, r := range c.Requires {
			if !slices.Contains(selected, r) && !have(r) {
				rc, _ := ByID(r)
				return fmt.Errorf("%s adds detail to %s; select %s too", c.Name, rc.Name, rc.Name)
			}
		}
	}
	return nil
}
