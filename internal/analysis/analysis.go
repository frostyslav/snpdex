// Package analysis compares a genome with the reference data and produces
// findings: ClinVar variants the person carries, ClinPGx statements that
// apply to the person's genotype, and GWAS Catalog associations whose risk
// allele the person carries, and SNPedia ratings of the person's genotype.
//
// Chip files, ClinVar and ClinPGx all report alleles on the plus strand, so
// their alleles are compared directly. The GWAS Catalog gives the risk allele
// as each study reported it, which is occasionally the minus strand; see
// gwasStrand for how that is detected and converted. SNPedia names the strand
// of each variant; see snpediaStrand.
package analysis

import (
	"hash/fnv"
	"slices"
	"sort"
	"strconv"
	"strings"

	"github.com/frostyslav/snpdex/internal/clinpgx"
	"github.com/frostyslav/snpdex/internal/clinvar"
	"github.com/frostyslav/snpdex/internal/genome"
	"github.com/frostyslav/snpdex/internal/gwas"
	"github.com/frostyslav/snpdex/internal/snpedia"
)

// Source names, as used in findings and filters.
const (
	SourceClinVar = "clinvar"
	SourceClinPGx = "clinpgx"
	SourceGWAS    = "gwas"
	SourceSNPedia = "snpedia"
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
	ID         string `json:"id"` // "clinvar:15333", "clinpgx:1449309937", "gwas:rs123-A-1f2e3d4c5b6a7980" or "snpedia:rs1801133-CT"
	Source     string `json:"source"`
	RSID       string `json:"rsid"`
	Gene       string `json:"gene"`
	Chromosome string `json:"chromosome"`
	Position   int    `json:"position"`
	Genotype   string `json:"genotype"` // the person's call, for example "A/G"
	// Importance orders findings: higher is more important. It combines the
	// ClinVar classification and review stars, or the ClinPGx evidence level.
	Importance float64 `json:"importance"`
	Label      string  `json:"label"`   // "Pathogenic", "Drug response", "Level 1A", "Association", ...
	Summary    string  `json:"summary"` // conditions, the ClinPGx statement, or the GWAS trait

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
	// Inheritance lists how the conditions are inherited, for example
	// "Autosomal recessive". Implication is "carrier" or "may_be_affected"
	// when the inheritance and the number of copies tell which. Validity is
	// ClinGen's verdict on the gene and condition. All are empty without
	// the MedGen and ClinGen catalogues.
	Inheritance []string   `json:"inheritance,omitempty"`
	Implication string     `json:"implication,omitempty"`
	Validity    []Validity `json:"validity,omitempty"`

	// ClinPGx
	Level      string          `json:"level,omitempty"`
	Categories []string        `json:"categories,omitempty"`
	Drugs      []string        `json:"drugs,omitempty"`
	Phenotypes []string        `json:"phenotypes,omitempty"`
	Others     []OtherGenotype `json:"others,omitempty"`
	// GWAS Catalog. Copies and Zygosity count the risk allele, which is on the
	// plus strand. ReportedAllele is the allele as the study reported it; it
	// differs from RiskAllele when Strand is "converted".
	RiskAllele      string   `json:"risk_allele,omitempty"`
	ReportedAllele  string   `json:"reported_allele,omitempty"`
	Strand          string   `json:"strand,omitempty"` // "as reported" or "converted"
	PValue          string   `json:"p_value,omitempty"`
	Effect          string   `json:"effect,omitempty"`
	RiskAlleleAF    *float64 `json:"risk_allele_freq,omitempty"`
	Studies         int      `json:"studies,omitempty"`
	TraitCategories []string `json:"trait_categories,omitempty"`
	Citation        string   `json:"citation,omitempty"`
	StudyTitle      string   `json:"study_title,omitempty"`
	PubMedID        string   `json:"pubmed_id,omitempty"`

	// SNPedia. Magnitude is SNPedia's measure of importance and Repute is
	// "Good" or "Bad". Strand is "as reported" or "converted" like for GWAS,
	// and StrandBasis says how it was decided: "clinvar" (the alleles ClinVar
	// lists), "orientation" (SNPedia's own orientation field) or "assumed"
	// (SNPedia gives none). ReportedGenotype is the genotype as SNPedia writes
	// it, set when the strand was converted.
	Magnitude        float64 `json:"magnitude,omitempty"`
	Repute           string  `json:"repute,omitempty"`
	StrandBasis      string  `json:"strand_basis,omitempty"`
	ReportedGenotype string  `json:"reported_genotype,omitempty"`

	URL string `json:"url"`
}

// Check counts how well the chip's alleles agree with ClinVar's. At an rsID
// where ClinVar lists the reference and alternative alleles, a call with any
// other base means the chip and ClinVar disagree about the strand or the
// variant; a high share suggests a problem with the file.
type Check struct {
	Checked    int `json:"checked"`
	Mismatches int `json:"mismatches"`
	// GWASConverted counts GWAS associations whose risk allele was reported
	// on the minus strand and converted. GWASUnclear counts associations left
	// out because the strand could not be told from the genotype.
	GWASConverted int `json:"gwas_converted"`
	GWASUnclear   int `json:"gwas_unclear"`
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

// gwasImportance ranks GWAS associations below every ClinVar and ClinPGx
// finding (which start at 1), by significance. It grows with -log10(p) without
// a cap, so p = 1E-300 still ranks above 1E-200, and stays below 0.8.
func gwasImportance(mlogP float64) float64 {
	m := max(mlogP, 0)
	return 0.3 + 0.5*m/(m+20)
}

// gwasID identifies an association across updates: the rsID, the allele as
// reported and a hash of the trait.
func gwasID(a *gwas.Association) string {
	h := fnv.New64a()
	_, _ = h.Write([]byte(strings.ToLower(a.Trait))) // writing to a hash cannot fail
	return "gwas:" + a.RSID + "-" + a.Allele + "-" + strconv.FormatUint(h.Sum64(), 16)
}

func complementBase(b byte) byte {
	switch b {
	case 'A':
		return 'T'
	case 'T':
		return 'A'
	case 'C':
		return 'G'
	case 'G':
		return 'C'
	}
	return b
}

// Strand outcomes of a GWAS risk allele.
const (
	strandAsReported = "as reported"
	strandConverted  = "converted"
	strandUnclear    = "unclear"
)

// gwasStrand decides which plus-strand allele a reported GWAS risk allele r
// stands for, using the person's call, the only plus-strand evidence
// available for most GWAS variants. Sites are assumed to have two alleles.
//
//   - The call contains r: r is taken as reported. (At an A/T or C/G site a
//     minus-strand report cannot be detected; no data here can tell.)
//   - The call contains neither r nor its complement: no copies either way.
//   - The call is heterozygous with the complement of r, for example r = T
//     and the call A/G: the site's alleles are A and G, so T cannot be one
//     of them, and the study reported the minus strand. The risk allele is A.
//   - The call is homozygous for the complement, for example r = T and A/A:
//     either the site is A/T and the person has no copies, or the report was
//     on the minus strand and the person has two. That is left out.
func gwasStrand(call genome.Call, r byte) (allele byte, strand string) {
	c := complementBase(r)
	switch {
	case call.A1 == r || call.A2 == r:
		return r, strandAsReported
	case call.A1 != c && call.A2 != c:
		return r, strandAsReported
	case call.A1 != call.A2:
		return c, strandConverted
	}
	return 0, strandUnclear
}

func gwasURL(rsid string) string {
	return "https://www.ebi.ac.uk/gwas/variants/" + rsid
}

func clinvarURL(id int64) string {
	return "https://www.ncbi.nlm.nih.gov/clinvar/variation/" + strconv.FormatInt(id, 10) + "/"
}

// Build matches the genome against ClinVar records, ClinPGx annotations and
// GWAS Catalog associations. The findings are sorted by importance, highest
// first.
func Build(g *genome.Genome, cv []clinvar.Record, pgx []clinpgx.Annotation, gw []gwas.Association) ([]Finding, Check) {
	return BuildWith(g, cv, pgx, gw, nil)
}

// BuildWith is Build with the catalogues that add detail to the findings.
// ref may be nil.
func BuildWith(g *genome.Genome, cv []clinvar.Record, pgx []clinpgx.Annotation, gw []gwas.Association, ref *Reference) ([]Finding, Check) {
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
			out = append(out, clinvarFinding(call, r, copies, ref))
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
	for i := range gw {
		a := &gw[i]
		call, ok := g.Lookup(a.RSID)
		if !ok || !callable(call) || len(a.Allele) != 1 {
			continue
		}
		allele, strand := gwasStrand(call, a.Allele[0])
		if strand == strandUnclear {
			chk.GWASUnclear++
			continue
		}
		copies := 0
		for _, b := range []byte{call.A1, call.A2} {
			if b == allele {
				copies++
			}
		}
		if copies == 0 {
			continue
		}
		if strand == strandConverted {
			chk.GWASConverted++
		}
		out = append(out, gwasFinding(call, a, string(allele), strand, copies, ref))
	}
	out = append(out, snpediaFindings(g, ref, byRS)...)
	Sort(out, "importance", true)
	return out, chk
}

func gwasFinding(call genome.Call, a *gwas.Association, allele, strand string, copies int, ref *Reference) Finding {
	f := Finding{
		ID:              gwasID(a),
		Source:          SourceGWAS,
		RSID:            a.RSID,
		Gene:            a.Gene,
		Chromosome:      call.Chrom,
		Position:        call.Pos,
		Genotype:        call.Genotype(),
		Importance:      gwasImportance(a.MLogP),
		Label:           "Association",
		Summary:         a.Trait,
		Copies:          copies,
		Zygosity:        zygosity(copies, call.Chrom),
		RiskAllele:      allele,
		ReportedAllele:  a.Allele,
		Strand:          strand,
		PValue:          a.PValue,
		Effect:          a.Effect,
		Studies:         a.Studies,
		Citation:        citation(a),
		StudyTitle:      a.Study,
		PubMedID:        a.PubMed,
		URL:             gwasURL(a.RSID),
		TraitCategories: ref.traitCategories(a.Trait),
	}
	if a.HasRiskAF {
		af := a.RiskAF
		f.RiskAlleleAF = &af
	}
	return f
}

// snpediaImportance ranks SNPedia ratings below every other source, by
// magnitude. Magnitudes run from 0 to about 10; larger ones count as 10.
func snpediaImportance(magnitude float64) float64 {
	return 0.05 + 0.2*min(max(magnitude, 0), 10)/10
}

func subset(a, of map[byte]bool) bool {
	for b := range a {
		if !of[b] {
			return false
		}
	}
	return true
}

// Strand bases of a SNPedia rating.
const (
	basisClinVar     = "clinvar"
	basisOrientation = "orientation"
	basisAssumed     = "assumed"
)

// snpediaStrand decides whether the alleles SNPedia uses at one variant are
// on the minus strand, so that they must be complemented to match a chip file.
//
// alleles are all the bases SNPedia's genotypes at the variant use. known are
// the bases ClinVar lists there (plus strand); it is empty when ClinVar has no
// record of the variant.
//
//   - When ClinVar's bases fit SNPedia's as written but not complemented, or
//     the other way round, that decides. This overrides SNPedia's orientation
//     field, which disagreed with ClinVar for about 6% of the ratings that
//     snpdex keeps.
//   - Otherwise SNPedia's orientation field decides: "minus" converts. This
//     is all there is at A/T and C/G sites, where both strands use the same
//     two bases, and at variants ClinVar does not list.
//   - Without an orientation, the alleles are taken as written.
func snpediaStrand(alleles, known map[byte]bool, orientation string) (minus bool, basis string) {
	if len(known) > 0 {
		comp := make(map[byte]bool, len(alleles))
		for b := range alleles {
			comp[complementBase(b)] = true
		}
		direct, converted := subset(alleles, known), subset(comp, known)
		if direct != converted {
			return converted, basisClinVar
		}
	}
	switch orientation {
	case snpedia.OrientationMinus:
		return true, basisOrientation
	case snpedia.OrientationPlus:
		return false, basisOrientation
	}
	return false, basisAssumed
}

// snpediaFindings matches the person's calls with SNPedia's genotype ratings.
// cvByRS holds the ClinVar records at the person's rsIDs.
func snpediaFindings(g *genome.Genome, ref *Reference, cvByRS map[string][]*clinvar.Record) []Finding {
	if ref == nil || len(ref.SNPedia) == 0 {
		return nil
	}
	byRS := map[string][]*snpedia.Genotype{}
	for i := range ref.SNPedia {
		r := &ref.SNPedia[i]
		byRS[r.RSID] = append(byRS[r.RSID], r)
	}
	var out []Finding
	for rsid, rows := range byRS {
		call, ok := g.Lookup(rsid)
		if !ok || !callable(call) {
			continue
		}
		alleles, known := map[byte]bool{}, map[byte]bool{}
		for _, r := range rows {
			alleles[r.A1[0]], alleles[r.A2[0]] = true, true
		}
		for _, r := range cvByRS[rsid] {
			known[r.Ref[0]], known[r.Alt[0]] = true, true
		}
		minus, basis := snpediaStrand(alleles, known, rows[0].Orientation)
		for _, r := range rows {
			a1, a2 := r.A1[0], r.A2[0]
			if minus {
				a1, a2 = complementBase(a1), complementBase(a2)
			}
			// The same two bases, in either order.
			if (call.A1 != a1 || call.A2 != a2) && (call.A1 != a2 || call.A2 != a1) {
				continue
			}
			out = append(out, snpediaFinding(call, r, minus, basis))
		}
	}
	return out
}

func snpediaFinding(call genome.Call, r *snpedia.Genotype, minus bool, basis string) Finding {
	copies := 2
	if call.A1 != call.A2 {
		copies = 1
	}
	summary := r.Summary
	if summary == "" {
		summary = "Rated by SNPedia"
	}
	f := Finding{
		ID:          "snpedia:" + r.RSID + "-" + r.A1 + r.A2,
		Source:      SourceSNPedia,
		RSID:        r.RSID,
		Gene:        r.Gene,
		Chromosome:  call.Chrom,
		Position:    call.Pos,
		Genotype:    call.Genotype(),
		Importance:  snpediaImportance(r.Magnitude),
		Label:       "Magnitude " + strconv.FormatFloat(r.Magnitude, 'f', -1, 64),
		Summary:     summary,
		Zygosity:    zygosity(copies, call.Chrom),
		Magnitude:   r.Magnitude,
		Repute:      r.Repute,
		Strand:      strandAsReported,
		StrandBasis: basis,
		URL:         "https://www.snpedia.com/index.php/R" + r.RSID[1:],
	}
	if minus {
		f.Strand = strandConverted
		f.ReportedGenotype = r.A1 + "/" + r.A2
	}
	return f
}

// citation formats "Author, Journal, 2017".
func citation(a *gwas.Association) string {
	var parts []string
	for _, p := range []string{a.Author, a.Journal, strings.SplitN(a.Date, "-", 2)[0]} {
		if p != "" {
			parts = append(parts, p)
		}
	}
	return strings.Join(parts, ", ")
}

// zygosity describes copies of an allele: 1 or 2.
func zygosity(copies int, chrom string) string {
	switch {
	case copies == 1:
		return "heterozygous"
	case chrom == "X" || chrom == "Y" || chrom == "MT":
		// Chips report one allele here for males, and the importer doubles it.
		return "homozygous or hemizygous"
	}
	return "homozygous"
}

func clinvarFinding(call genome.Call, r *clinvar.Record, copies int, ref *Reference) Finding {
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
	f.Zygosity = zygosity(copies, call.Chrom)
	ref.clinvarDetail(&f, r, copies)
	return f
}

// Filter selects findings. The zero value selects everything.
//
// A filter that only applies to some sources also limits the result to those
// sources: choosing ClinVar classes shows ClinVar findings, choosing ClinPGx
// levels shows ClinPGx findings, and choosing both shows both kinds. Hiding
// rare variants removes rare ClinVar findings and leaves the rest.
type Filter struct {
	Query      string   // case-insensitive match on rsID, gene, summary, conditions, drugs
	Source     string   // "clinvar", "clinpgx", "gwas" or "snpedia"
	Classes    []string // ClinVar classes
	Levels     []string // ClinPGx levels
	MinStars   int      // ClinVar review stars
	Zygosity   string   // "heterozygous" or "homozygous" (includes hemizygous); ClinVar, GWAS and SNPedia
	Chromosome string
	HideRare   bool   // hide ClinVar findings of rare variants
	Category   string // GWAS trait category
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
		cv, pgx := x.Source == SourceClinVar, x.Source == SourceClinPGx
		// Classes and levels select from their own source; together they
		// select from both.
		if classes != nil || levels != nil {
			inClass := cv && classes != nil && classes[x.Class]
			inLevel := pgx && levels != nil && levels[x.Level]
			if !inClass && !inLevel {
				continue
			}
		}
		switch {
		case f.Source != "" && x.Source != f.Source:
			continue
		case f.MinStars > 0 && (!cv || x.Stars < f.MinStars):
			continue
		case f.Zygosity != "" && (pgx || !strings.HasPrefix(x.Zygosity, f.Zygosity)):
			continue
		case f.Chromosome != "" && !strings.EqualFold(x.Chromosome, f.Chromosome):
			continue
		case f.HideRare && cv && x.Rare:
			continue
		case f.Category != "" && !slices.Contains(x.TraitCategories, f.Category):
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
	GWAS       int     `json:"gwas"`
	SNPedia    int     `json:"snpedia"`
	Attention  int     `json:"attention"` // pathogenic or likely pathogenic
	Classes    []Count `json:"classes"`
	Levels     []Count `json:"levels"`
	// TraitCategories counts GWAS findings per category, largest first. It
	// is empty without the trait category catalogue.
	TraitCategories []Count `json:"trait_categories"`
	Check           Check   `json:"check"`
}

// Summarize counts findings by source, class and level.
func Summarize(fs []Finding, g *genome.Genome, chk Check) Stats {
	s := Stats{GenomeSNPs: g.Len(), Findings: len(fs), Check: chk, TraitCategories: []Count{}}
	if g != nil {
		for _, c := range g.Calls {
			if c.NoCall() {
				s.NoCalls++
			}
		}
	}
	classes, levels, cats := map[string]int{}, map[string]int{}, map[string]int{}
	for i := range fs {
		for _, c := range fs[i].TraitCategories {
			cats[c]++
		}
		switch fs[i].Source {
		case SourceClinVar:
			s.ClinVar++
			classes[fs[i].Class]++
			if fs[i].Class == string(clinvar.Pathogenic) || fs[i].Class == string(clinvar.LikelyPathogenic) {
				s.Attention++
			}
		case SourceClinPGx:
			s.ClinPGx++
			levels[fs[i].Level]++
		case SourceGWAS:
			s.GWAS++
		case SourceSNPedia:
			s.SNPedia++
		}
	}
	for _, c := range clinvar.Classes {
		s.Classes = append(s.Classes, Count{Name: string(c), Label: c.Label(), Count: classes[string(c)]})
	}
	for _, l := range clinpgx.Levels {
		s.Levels = append(s.Levels, Count{Name: l, Label: "Level " + l, Count: levels[l]})
	}
	for c, n := range cats {
		s.TraitCategories = append(s.TraitCategories, Count{Name: c, Label: c, Count: n})
	}
	sort.Slice(s.TraitCategories, func(i, j int) bool {
		a, b := s.TraitCategories[i], s.TraitCategories[j]
		if a.Count != b.Count {
			return a.Count > b.Count
		}
		return a.Name < b.Name
	})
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
