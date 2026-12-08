package analysis

import (
	"strings"

	"github.com/frostyslav/snpdex/internal/clingen"
	"github.com/frostyslav/snpdex/internal/clinvar"
	"github.com/frostyslav/snpdex/internal/medgen"
	"github.com/frostyslav/snpdex/internal/snpedia"
)

// Reference holds the catalogues that add detail to findings. Each part is
// optional: a nil map means the catalogue was not downloaded, and a nil
// *Reference adds nothing.
type Reference struct {
	// Inheritance maps a MedGen concept ID to inheritance mode codes.
	Inheritance map[string][]string
	// Validity maps clingen.Key(gene, mondoID) to ClinGen's curation.
	Validity map[string]clingen.Curation
	// Categories maps a GWAS trait, in lowercase, to its categories.
	Categories map[string][]string
	// SNPedia holds SNPedia's ratings of genotypes at the person's rsIDs. Unlike
	// the other parts it produces findings of its own.
	SNPedia []snpedia.Genotype
}

// Validity is ClinGen's verdict on a gene-disease pair behind a finding.
type Validity struct {
	Gene           string `json:"gene"`
	Disease        string `json:"disease"`
	Classification string `json:"classification"`
	MOI            string `json:"moi,omitempty"`
	URL            string `json:"url,omitempty"`
}

// What a variant means for the person.
const (
	ImplCarrier       = "carrier"         // one copy, recessive: usually not affected
	ImplMayBeAffected = "may_be_affected" // dominant, or two copies of a recessive variant
)

// clinvarDetail adds the inheritance and ClinGen validity of the variant's
// conditions to a ClinVar finding.
func (ref *Reference) clinvarDetail(f *Finding, r *clinvar.Record, copies int) {
	if ref == nil {
		return
	}
	medgenModes, clingenModes := map[string]bool{}, map[string]bool{}
	seen := map[string]bool{}
	for _, ids := range r.ConditionIDs {
		for _, id := range ids {
			switch kind, v, _ := strings.Cut(id, ":"); kind {
			case "MedGen":
				for _, m := range ref.Inheritance[v] {
					medgenModes[m] = true
				}
			case "MONDO":
				// ClinVar writes MONDO IDs as "MONDO:MONDO:0019200".
				mondo := "MONDO:" + strings.TrimPrefix(v, "MONDO:")
				for _, gene := range r.Genes {
					key := clingen.Key(gene, mondo)
					c, ok := ref.Validity[key]
					if !ok || seen[key] {
						continue
					}
					seen[key] = true
					f.Validity = append(f.Validity, Validity{Gene: c.Gene, Disease: c.Disease,
						Classification: c.Classification, MOI: medgen.Label(c.MOI), URL: c.URL})
					if c.MOI != "" {
						clingenModes[c.MOI] = true
					}
				}
			}
		}
	}
	// ClinGen states the inheritance for a gene and disease; it fills in when
	// MedGen has nothing for the variant's conditions.
	modes := medgenModes
	if len(modes) == 0 {
		modes = clingenModes
	}
	for _, m := range []string{medgen.AutosomalDominant, medgen.AutosomalRecessive, medgen.XLinkedDominant,
		medgen.XLinkedRecessive, medgen.XLinked, medgen.YLinked, medgen.Mitochondrial} {
		if modes[m] {
			f.Inheritance = append(f.Inheritance, medgen.Label(m))
		}
	}
	if f.Class == string(clinvar.Pathogenic) || f.Class == string(clinvar.LikelyPathogenic) || f.Class == string(clinvar.Conflicting) {
		f.Implication = implication(modes, copies, r.Chrom)
	}
}

// implication says what the number of copies means given the conditions'
// inheritance. It stays silent unless every known mode is autosomal, and for
// conditions with both modes when one copy would mean different things.
func implication(modes map[string]bool, copies int, chrom string) string {
	switch chrom {
	case "X", "Y", "MT":
		return ""
	}
	ad, ar := modes[medgen.AutosomalDominant], modes[medgen.AutosomalRecessive]
	for m := range modes {
		if m != medgen.AutosomalDominant && m != medgen.AutosomalRecessive {
			return ""
		}
	}
	switch {
	case copies == 1 && ar && !ad:
		return ImplCarrier
	case copies == 1 && ad && !ar:
		return ImplMayBeAffected
	case copies == 2 && (ad || ar):
		return ImplMayBeAffected
	}
	return ""
}

// traitCategories returns the categories of a GWAS trait. The catalog joins
// several ontology terms with ", ", so when the whole trait has no category
// each part is tried.
func (ref *Reference) traitCategories(trait string) []string {
	if ref == nil || len(ref.Categories) == 0 {
		return nil
	}
	key := strings.ToLower(trait)
	if cats, ok := ref.Categories[key]; ok {
		return cats
	}
	var out []string
	seen := map[string]bool{}
	for _, part := range strings.Split(key, ", ") {
		for _, c := range ref.Categories[part] {
			if !seen[c] {
				seen[c] = true
				out = append(out, c)
			}
		}
	}
	return out
}
