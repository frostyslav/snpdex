// Package analysis compares a genome with the reference data and produces
// findings: ClinVar variants the person carries and ClinPGx statements that
// apply to the person's genotype.
//
// Chip files, ClinVar and ClinPGx all report alleles on the plus strand, so
// alleles are compared directly, without strand flipping.
package analysis

import (
	"sort"
	"strconv"
	"strings"

	"github.com/frostyslav/snpdex/internal/clinpgx"
	"github.com/frostyslav/snpdex/internal/clinvar"
	"github.com/frostyslav/snpdex/internal/genome"
)

// Source names, as used in findings and filters.
const (
	SourceClinVar = "clinvar"
	SourceClinPGx = "clinpgx"
)

// RareAF is the allele frequency below which a variant counts as rare. Chip
// calls of rare variants are often wrong (Weedon et al., BMJ 2021).
const RareAF = 0.001

// OtherGenotype is a ClinPGx statement for a genotype the person does not have.
type OtherGenotype struct {
	Genotype string `json:"genotype"`
	Text     string `json:"text"`
}

// Finding is one result shown to the user.
type Finding struct {
	ID         string `json:"id"` // "clinvar:15333" or "clinpgx:1449309937"
	Source     string `json:"source"`
	RSID       string `json:"rsid"`
	Gene       string `json:"gene"`
	Chromosome string `json:"chromosome"`
	Position   int    `json:"position"`
	Genotype   string `json:"genotype"` // the person's call, for example "A/G"
	// Importance orders findings: higher is more important. It combines the
	// ClinVar classification and review stars, or the ClinPGx evidence level.
	Importance float64 `json:"importance"`
	Label      string  `json:"label"`   // "Pathogenic", "Drug response", "Level 1A", ...
	Summary    string  `json:"summary"` // conditions, or the ClinPGx statement

	// ClinVar
	Class        string   `json:"class,omitempty"`
	Ref          string   `json:"ref,omitempty"`
	Alt          string   `json:"alt,omitempty"`
	Copies       int      `json:"copies,omitempty"` // copies of the ClinVar allele: 1 or 2
	Zygosity     string   `json:"zygosity,omitempty"`
	Significance string   `json:"significance,omitempty"`
	ReviewStatus string   `json:"review_status,omitempty"`
	Stars        int      `json:"stars"`
	Conditions   []string `json:"conditions,omitempty"`
	AlleleFreq   *float64 `json:"allele_freq,omitempty"`
	Rare         bool     `json:"rare"`

	// ClinPGx
	Level      string          `json:"level,omitempty"`
	Categories []string        `json:"categories,omitempty"`
	Drugs      []string        `json:"drugs,omitempty"`
	Phenotypes []string        `json:"phenotypes,omitempty"`
	Others     []OtherGenotype `json:"others,omitempty"`

	URL string `json:"url"`
}

// Check counts how well the chip's alleles agree with ClinVar's. At an rsID
// where ClinVar lists the reference and alternative alleles, a call with any
// other base means the chip and ClinVar disagree about the strand or the
// variant; a high share suggests a problem with the file.
type Check struct {
	Checked    int `json:"checked"`
	Mismatches int `json:"mismatches"`
}

func callable(c genome.Call) bool {
	isBase := func(b byte) bool { return b == 'A' || b == 'C' || b == 'G' || b == 'T' }
	return isBase(c.A1) && isBase(c.A2)
}

func classImportance(c clinvar.Class) float64 {
	switch c {
	case clinvar.Pathogenic:
		return 5
	case clinvar.LikelyPathogenic:
		return 4.5
	case clinvar.Conflicting:
		return 3
	case clinvar.DrugResponse:
		return 2.5
	case clinvar.Risk:
		return 2
	case clinvar.Protective:
		return 1.5
	}
	return 1
}

func levelImportance(level string) float64 {
	switch level {
	case "1A":
		return 4.4
	case "1B":
		return 4
	case "2A":
		return 3.4
	case "2B":
		return 2.8
	case "3":
		return 1.8
	}
	return 1.2
}

func clinvarURL(id int64) string {
	return "https://www.ncbi.nlm.nih.gov/clinvar/variation/" + strconv.FormatInt(id, 10) + "/"
}

// Build matches the genome against ClinVar records and ClinPGx annotations.
// The findings are sorted by importance, highest first.
func Build(g *genome.Genome, cv []clinvar.Record, pgx []clinpgx.Annotation) ([]Finding, Check) {
	var out []Finding
	var chk Check
	if g.Len() == 0 {
		return out, chk
	}

	byRS := map[string][]*clinvar.Record{}
	for i := range cv {
		byRS[cv[i].RSID] = append(byRS[cv[i].RSID], &cv[i])
	}
	for rsid, recs := range byRS {
		call, ok := g.Lookup(rsid)
		if !ok || !callable(call) {
			continue
		}
		known := map[byte]bool{}
		for _, r := range recs {
			known[r.Ref[0]], known[r.Alt[0]] = true, true
		}
		chk.Checked++
		if !known[call.A1] || !known[call.A2] {
			chk.Mismatches++
			continue // the call does not fit ClinVar's alleles; do not guess
		}
		for _, r := range recs {
			copies := 0
			for _, b := range []byte{call.A1, call.A2} {
				if b == r.Alt[0] {
					copies++
				}
			}
			if copies == 0 {
				continue
			}
			out = append(out, clinvarFinding(call, r, copies))
		}
	}

	for i := range pgx {
		a := &pgx[i]
		call, ok := g.Lookup(a.RSID)
		if !ok || !callable(call) {
			continue
		}
		yours := string([]byte{call.A1, call.A2}) // sorted by the importer
		var text string
		var matched bool
		var others []OtherGenotype
		for _, gt := range a.Genotypes {
			canon, ok := clinpgx.Canonical(gt.Genotype)
			if ok && canon == yours && !matched {
				text, matched = gt.Text, true
				continue
			}
			others = append(others, OtherGenotype{Genotype: gt.Genotype, Text: gt.Text})
		}
		if !matched {
			continue
		}
		out = append(out, Finding{
			ID:         "clinpgx:" + a.ID,
			Source:     SourceClinPGx,
			RSID:       a.RSID,
			Gene:       a.Gene,
			Chromosome: call.Chrom,
			Position:   call.Pos,
			Genotype:   call.Genotype(),
			Importance: levelImportance(a.Level),
			Label:      "Level " + a.Level,
			Summary:    text,
			Level:      a.Level,
			Categories: a.Categories,
			Drugs:      a.Drugs,
			Phenotypes: a.Phenotypes,
			Others:     others,
			URL:        a.URL,
		})
	}
	Sort(out, "importance", true)
	return out, chk
}

func clinvarFinding(call genome.Call, r *clinvar.Record, copies int) Finding {
	f := Finding{
		ID:           "clinvar:" + strconv.FormatInt(r.VariationID, 10),
		Source:       SourceClinVar,
		RSID:         r.RSID,
		Gene:         strings.Join(r.Genes, ", "),
		Chromosome:   r.Chrom,
		Position:     r.Pos,
		Genotype:     call.Genotype(),
		Importance:   classImportance(r.Class) + 0.1*float64(r.Stars),
		Label:        r.Class.Label(),
		Summary:      strings.Join(r.Conditions, "; "),
		Class:        string(r.Class),
		Ref:          r.Ref,
		Alt:          r.Alt,
		Copies:       copies,
		Significance: r.Significance,
		ReviewStatus: r.ReviewStatus,
		Stars:        r.Stars,
		Conditions:   r.Conditions,
		Rare:         !r.HasAF || r.MaxAF < RareAF,
		URL:          clinvarURL(r.VariationID),
	}
	if r.HasAF {
		af := r.MaxAF
		f.AlleleFreq = &af
	}
	switch {
	case copies == 1:
		f.Zygosity = "heterozygous"
	case call.Chrom == "X" || call.Chrom == "Y" || call.Chrom == "MT":
		// Chips report one allele here for males, and the importer doubles it.
		f.Zygosity = "homozygous or hemizygous"
	default:
		f.Zygosity = "homozygous"
	}
	return f
}

// Filter selects findings. The zero value selects everything.
type Filter struct {
	Query      string   // case-insensitive match on rsID, gene, summary, conditions, drugs
	Source     string   // "clinvar" or "clinpgx"
	Classes    []string // ClinVar classes; ClinPGx findings pass
	Levels     []string // ClinPGx levels; ClinVar findings pass
	MinStars   int      // ClinVar only
	Zygosity   string   // "heterozygous" or "homozygous" (includes hemizygous); ClinVar only
	Chromosome string
	HideRare   bool // hide ClinVar findings of rare variants
}

func set(list []string) map[string]bool {
	if len(list) == 0 {
		return nil
	}
	m := make(map[string]bool, len(list))
	for _, v := range list {
		m[v] = true
	}
	return m
}

// Apply returns the findings that pass the filter, in their original order.
func (f Filter) Apply(in []Finding) []Finding {
	q := strings.ToLower(strings.TrimSpace(f.Query))
	classes, levels := set(f.Classes), set(f.Levels)
	out := make([]Finding, 0, len(in))
	for i := range in {
		x := &in[i]
		cv := x.Source == SourceClinVar
		switch {
		case f.Source != "" && x.Source != f.Source:
			continue
		case classes != nil && cv && !classes[x.Class]:
			continue
		case levels != nil && !cv && !levels[x.Level]:
			continue
		case f.MinStars > 0 && cv && x.Stars < f.MinStars:
			continue
		case f.Zygosity != "" && cv && !strings.HasPrefix(x.Zygosity, f.Zygosity):
			continue
		case f.Chromosome != "" && !strings.EqualFold(x.Chromosome, f.Chromosome):
			continue
		case f.HideRare && cv && x.Rare:
			continue
		case q != "" && !matches(x, q):
			continue
		}
		out = append(out, *x)
	}
	return out
}

func matches(x *Finding, q string) bool {
	fields := []string{x.RSID, x.Gene, x.Summary, x.Label, x.Genotype}
	fields = append(fields, x.Conditions...)
	fields = append(fields, x.Drugs...)
	fields = append(fields, x.Phenotypes...)
	for _, s := range fields {
		if strings.Contains(strings.ToLower(s), q) {
			return true
		}
	}
	return false
}

// SortFields lists the fields Sort accepts.
var SortFields = []string{"importance", "rsid", "gene", "chromosome", "source"}

func chromRank(c string) int {
	switch strings.ToUpper(c) {
	case "X":
		return 23
	case "Y":
		return 24
	case "MT":
		return 25
	}
	if n, err := strconv.Atoi(c); err == nil {
		return n
	}
	return 100
}

// Sort orders findings in place. Ties break on rsID, then ID, so the order is
// stable between requests. An unknown field sorts by importance.
func Sort(fs []Finding, field string, desc bool) {
	cmp := func(a, b *Finding) int {
		switch field {
		case "rsid":
			return strings.Compare(a.RSID, b.RSID)
		case "gene":
			return strings.Compare(strings.ToLower(a.Gene), strings.ToLower(b.Gene))
		case "chromosome":
			if d := chromRank(a.Chromosome) - chromRank(b.Chromosome); d != 0 {
				return d
			}
			return a.Position - b.Position
		case "source":
			return strings.Compare(a.Source, b.Source)
		}
		switch {
		case a.Importance < b.Importance:
			return -1
		case a.Importance > b.Importance:
			return 1
		}
		return 0
	}
	sort.SliceStable(fs, func(i, j int) bool {
		c := cmp(&fs[i], &fs[j])
		if c == 0 {
			if fs[i].RSID != fs[j].RSID {
				return fs[i].RSID < fs[j].RSID
			}
			return fs[i].ID < fs[j].ID
		}
		if desc {
			return c > 0
		}
		return c < 0
	})
}

// Count is a label with a count.
type Count struct {
	Name  string `json:"name"`
	Label string `json:"label"`
	Count int    `json:"count"`
}

// Stats summarizes findings.
type Stats struct {
	GenomeSNPs int     `json:"genome_snps"`
	NoCalls    int     `json:"no_calls"`
	Findings   int     `json:"findings"`
	ClinVar    int     `json:"clinvar"`
	ClinPGx    int     `json:"clinpgx"`
	Attention  int     `json:"attention"` // pathogenic or likely pathogenic
	Classes    []Count `json:"classes"`
	Levels     []Count `json:"levels"`
	Check      Check   `json:"check"`
}

// Summarize counts findings by source, class and level.
func Summarize(fs []Finding, g *genome.Genome, chk Check) Stats {
	s := Stats{GenomeSNPs: g.Len(), Findings: len(fs), Check: chk}
	if g != nil {
		for _, c := range g.Calls {
			if c.NoCall() {
				s.NoCalls++
			}
		}
	}
	classes, levels := map[string]int{}, map[string]int{}
	for i := range fs {
		if fs[i].Source == SourceClinVar {
			s.ClinVar++
			classes[fs[i].Class]++
			if fs[i].Class == string(clinvar.Pathogenic) || fs[i].Class == string(clinvar.LikelyPathogenic) {
				s.Attention++
			}
		} else {
			s.ClinPGx++
			levels[fs[i].Level]++
		}
	}
	for _, c := range clinvar.Classes {
		s.Classes = append(s.Classes, Count{Name: string(c), Label: c.Label(), Count: classes[string(c)]})
	}
	for _, l := range clinpgx.Levels {
		s.Levels = append(s.Levels, Count{Name: l, Label: "Level " + l, Count: levels[l]})
	}
	return s
}

// Chromosomes lists the chromosomes of the findings, in genome order.
func Chromosomes(fs []Finding) []string {
	seen := map[string]bool{}
	var out []string
	for i := range fs {
		if c := fs[i].Chromosome; c != "" && !seen[c] {
			seen[c] = true
			out = append(out, c)
		}
	}
	sort.Slice(out, func(i, j int) bool { return chromRank(out[i]) < chromRank(out[j]) })
	return out
}
