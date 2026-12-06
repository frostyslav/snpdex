package analysis

import (
	"sort"
	"strings"
	"testing"

	"github.com/frostyslav/snpdex/internal/clingen"
	"github.com/frostyslav/snpdex/internal/clinpgx"
	"github.com/frostyslav/snpdex/internal/clinvar"
	"github.com/frostyslav/snpdex/internal/genome"
	"github.com/frostyslav/snpdex/internal/gwas"
)

func testGenome(t *testing.T, rows ...string) *genome.Genome {
	t.Helper()
	g, _, err := genome.Parse(strings.NewReader(strings.Join(rows, "\n") + "\n"))
	if err != nil {
		t.Fatal(err)
	}
	return g
}

func rec(id int64, rsid, chrom, ref, alt string, class clinvar.Class, stars int) clinvar.Record {
	return clinvar.Record{VariationID: id, RSID: rsid, Chrom: chrom, Pos: int(id), Ref: ref, Alt: alt, Class: class,
		Stars: stars, Genes: []string{"G" + rsid}, Conditions: []string{"condition " + rsid}, Significance: class.Label()}
}

func ids(fs []Finding) string {
	var out []string
	for _, f := range fs {
		out = append(out, f.ID)
	}
	sort.Strings(out)
	return strings.Join(out, ",")
}

func TestClinVarZygosityAndMismatches(t *testing.T) {
	g := testGenome(t,
		"rs1\t1\t1\tAG", // heterozygous carrier
		"rs2\t2\t2\tGG", // homozygous carrier
		"rs3\t3\t3\tAA", // reference: not a carrier
		"rs4\t4\t4\tCT", // T is neither ref nor alt: mismatch
		"rs5\t5\t5\t--", // no-call
		"rs6\tX\t6\tG",  // male X call, doubled by the importer
		"rs7\t7\t7\tAC", // second alt at a multi-allelic site
	)
	cv := []clinvar.Record{
		rec(1, "rs1", "1", "A", "G", clinvar.Pathogenic, 3),
		rec(2, "rs2", "2", "A", "G", clinvar.LikelyPathogenic, 1),
		rec(3, "rs3", "3", "A", "G", clinvar.Pathogenic, 2),
		rec(4, "rs4", "4", "C", "G", clinvar.Pathogenic, 2),
		rec(5, "rs5", "5", "A", "G", clinvar.Pathogenic, 2),
		rec(6, "rs6", "X", "A", "G", clinvar.Risk, 0),
		rec(71, "rs7", "7", "A", "G", clinvar.Pathogenic, 1),
		rec(72, "rs7", "7", "A", "C", clinvar.DrugResponse, 1),
		rec(8, "rs8", "8", "A", "G", clinvar.Pathogenic, 1), // not in the genome
	}
	fs, chk := Build(g, cv, nil, nil)
	if got := ids(fs); got != "clinvar:1,clinvar:2,clinvar:6,clinvar:72" {
		t.Fatalf("findings = %s", got)
	}
	// rs1, rs2, rs3, rs4, rs6, rs7 were checked; only rs4 mismatched.
	if chk.Checked != 6 || chk.Mismatches != 1 {
		t.Errorf("check = %+v", chk)
	}
	by := map[string]Finding{}
	for _, f := range fs {
		by[f.ID] = f
	}
	if f := by["clinvar:1"]; f.Copies != 1 || f.Zygosity != "heterozygous" || f.Genotype != "A/G" || f.Label != "Pathogenic" || f.Summary != "condition rs1" {
		t.Errorf("rs1 = %+v", f)
	}
	if f := by["clinvar:2"]; f.Copies != 2 || f.Zygosity != "homozygous" {
		t.Errorf("rs2 = %+v", f)
	}
	if f := by["clinvar:6"]; f.Zygosity != "homozygous or hemizygous" {
		t.Errorf("rs6 = %+v", f)
	}
	if fs[0].ID != "clinvar:1" {
		t.Errorf("highest importance first: got %s", fs[0].ID)
	}
	if !strings.HasSuffix(by["clinvar:1"].URL, "/clinvar/variation/1/") {
		t.Errorf("url = %s", by["clinvar:1"].URL)
	}
}

func TestRareFlag(t *testing.T) {
	g := testGenome(t, "rs1\t1\t1\tAG", "rs2\t1\t2\tAG", "rs3\t1\t3\tAG")
	common, rare := rec(1, "rs1", "1", "A", "G", clinvar.Risk, 1), rec(2, "rs2", "1", "A", "G", clinvar.Pathogenic, 1)
	common.MaxAF, common.HasAF = 0.2, true
	rare.MaxAF, rare.HasAF = 0.00001, true
	unknown := rec(3, "rs3", "1", "A", "G", clinvar.Pathogenic, 1)
	fs, _ := Build(g, []clinvar.Record{common, rare, unknown}, nil, nil)
	by := map[string]Finding{}
	for _, f := range fs {
		by[f.RSID] = f
	}
	if by["rs1"].Rare || !by["rs2"].Rare || !by["rs3"].Rare || by["rs1"].AlleleFreq == nil || by["rs3"].AlleleFreq != nil {
		t.Errorf("rare flags wrong: %+v", by)
	}
	if got := (Filter{HideRare: true}).Apply(fs); len(got) != 1 || got[0].RSID != "rs1" {
		t.Errorf("hide rare = %v", ids(got))
	}
}

func pgxAnnotation() clinpgx.Annotation {
	return clinpgx.Annotation{ID: "10", RSID: "rs4244285", Gene: "CYP2C19", Level: "1A",
		Categories: []string{"Efficacy"}, Drugs: []string{"clopidogrel"}, URL: "https://www.clinpgx.org/clinicalAnnotation/10",
		Genotypes: []clinpgx.Genotype{
			{Genotype: "AA", Text: "poor metabolizer text"},
			{Genotype: "GA", Text: "intermediate text"}, // unsorted on purpose
			{Genotype: "GG", Text: "normal text"},
			{Genotype: "del/del", Text: "not callable"},
		}}
}

func TestClinPGxMatchesGenotype(t *testing.T) {
	g := testGenome(t, "rs4244285\t10\t96541616\tAG")
	fs, _ := Build(g, nil, []clinpgx.Annotation{pgxAnnotation()}, nil)
	if len(fs) != 1 {
		t.Fatalf("findings = %d", len(fs))
	}
	f := fs[0]
	if f.Source != SourceClinPGx || f.Summary != "intermediate text" || f.Label != "Level 1A" || f.Genotype != "A/G" || len(f.Others) != 3 {
		t.Errorf("finding = %+v", f)
	}
	// No-calls and genotypes without a statement produce nothing.
	for _, gt := range []string{"--", "CC"} {
		fs, _ := Build(testGenome(t, "rs4244285\t10\t1\t"+gt), nil, []clinpgx.Annotation{pgxAnnotation()}, nil)
		if len(fs) != 0 {
			t.Errorf("%s: got %d findings", gt, len(fs))
		}
	}
}

func TestNoCallAndIndelCallsNeverMatch(t *testing.T) {
	g := testGenome(t, "rs1\t1\t1\t--", "rs2\t1\t2\tDI", "rs3\t1\t3\tXG")
	cv := []clinvar.Record{
		rec(1, "rs1", "1", "A", "G", clinvar.Pathogenic, 1),
		rec(2, "rs2", "1", "A", "G", clinvar.Pathogenic, 1),
		rec(3, "rs3", "1", "A", "G", clinvar.Pathogenic, 1),
	}
	fs, chk := Build(g, cv, nil, nil)
	if len(fs) != 0 || chk.Checked != 0 {
		t.Errorf("findings=%v check=%+v", ids(fs), chk)
	}
}

func TestFilter(t *testing.T) {
	g := testGenome(t, "rs1\t1\t1\tAG", "rs2\t2\t2\tGG", "rs4244285\t10\t3\tAG")
	cv := []clinvar.Record{rec(1, "rs1", "1", "A", "G", clinvar.Pathogenic, 3), rec(2, "rs2", "2", "A", "G", clinvar.Risk, 1)}
	fs, _ := Build(g, cv, []clinpgx.Annotation{pgxAnnotation()}, nil)
	cases := []struct {
		name string
		f    Filter
		want string
	}{
		{"all", Filter{}, "clinpgx:10,clinvar:1,clinvar:2"},
		{"source", Filter{Source: "clinpgx"}, "clinpgx:10"},
		{"class limits to ClinVar", Filter{Classes: []string{"risk"}}, "clinvar:2"},
		{"class and source", Filter{Source: "clinvar", Classes: []string{"risk"}}, "clinvar:2"},
		{"level limits to ClinPGx", Filter{Levels: []string{"1A"}}, "clinpgx:10"},
		{"level with no match", Filter{Levels: []string{"3"}}, ""},
		{"stars limit to ClinVar", Filter{MinStars: 2}, "clinvar:1"},
		{"zygosity leaves out ClinPGx", Filter{Zygosity: "homozygous"}, "clinvar:2"},
		{"chromosome", Filter{Chromosome: "2"}, "clinvar:2"},
		{"query gene", Filter{Query: "cyp2c19"}, "clinpgx:10"},
		{"query drug", Filter{Query: "CLOPIDOGREL"}, "clinpgx:10"},
		{"query condition", Filter{Query: "condition rs2"}, "clinvar:2"},
	}
	for _, c := range cases {
		if got := ids(c.f.Apply(fs)); got != c.want {
			t.Errorf("%s: got %s, want %s", c.name, got, c.want)
		}
	}
}

func TestSortAndSummarize(t *testing.T) {
	g := testGenome(t, "rs1\t1\t1\tAG", "rs2\t2\t2\tGG", "rs4244285\t10\t3\tAG", "rs9\t9\t9\t--")
	cv := []clinvar.Record{rec(1, "rs1", "1", "A", "G", clinvar.Pathogenic, 3), rec(2, "rs2", "2", "A", "G", clinvar.Risk, 1)}
	fs, chk := Build(g, cv, []clinpgx.Annotation{pgxAnnotation()}, nil)
	if fs[0].RSID != "rs1" || fs[1].RSID != "rs4244285" {
		t.Errorf("importance order: %s, %s", fs[0].RSID, fs[1].RSID)
	}
	Sort(fs, "chromosome", false)
	if fs[0].Chromosome != "1" || fs[2].Chromosome != "10" {
		t.Errorf("chromosome order: %v", ids(fs))
	}
	Sort(fs, "rsid", true)
	if fs[0].RSID != "rs4244285" {
		t.Errorf("rsid desc: %s", fs[0].RSID)
	}
	s := Summarize(fs, g, chk)
	if s.Findings != 3 || s.ClinVar != 2 || s.ClinPGx != 1 || s.Attention != 1 || s.NoCalls != 1 || s.GenomeSNPs != 4 {
		t.Errorf("stats = %+v", s)
	}
	if s.Classes[0].Name != "pathogenic" || s.Classes[0].Count != 1 || s.Levels[0].Name != "1A" || s.Levels[0].Count != 1 {
		t.Errorf("classes=%v levels=%v", s.Classes, s.Levels)
	}
	if got := strings.Join(Chromosomes(fs), ","); got != "1,2,10" {
		t.Errorf("chromosomes = %s", got)
	}
}

func gwasAssoc(rsid, allele, trait string, mlog float64) gwas.Association {
	return gwas.Association{RSID: rsid, Gene: "G" + rsid, Trait: trait, Allele: allele, PValue: "1E-10", MLogP: mlog,
		Effect: "1.2 [1.1-1.3]", RiskAF: 0.3, HasRiskAF: true, PubMed: "42", Author: "Doe J", Journal: "Nature",
		Date: "2017-10-23", Study: "A study", Accession: "GCST1", Studies: 3}
}

// gwasByRSID indexes GWAS findings by rsID; each test uses one trait per rsID.
func gwasByRSID(fs []Finding) map[string]Finding {
	m := map[string]Finding{}
	for _, f := range fs {
		if f.Source == SourceGWAS {
			m[f.RSID] = f
		}
	}
	return m
}

func rsids(fs []Finding) string {
	var out []string
	for _, f := range fs {
		out = append(out, f.RSID)
	}
	sort.Strings(out)
	return strings.Join(out, ",")
}

func TestGWASFindings(t *testing.T) {
	g := testGenome(t,
		"rs1\t1\t1\tAG", // one copy of the risk allele G
		"rs2\t2\t2\tGG", // two copies
		"rs3\t3\t3\tAA", // does not carry the risk allele G
		"rs4\t4\t4\t--", // no-call
		"rs6\tX\t6\tG",  // male X call, doubled by the importer
	)
	gw := []gwas.Association{
		gwasAssoc("rs1", "G", "height", 12),
		gwasAssoc("rs2", "G", "asthma", 300),
		gwasAssoc("rs3", "G", "height", 12),
		gwasAssoc("rs4", "G", "height", 12),
		gwasAssoc("rs5", "G", "height", 12), // not in the genome
		gwasAssoc("rs6", "G", "height", 12),
	}
	fs, chk := Build(g, nil, nil, gw)
	if got := rsids(fs); got != "rs1,rs2,rs6" {
		t.Fatalf("findings = %s", got)
	}
	if chk.Checked != 0 || chk.GWASConverted != 0 || chk.GWASUnclear != 0 {
		t.Errorf("check = %+v", chk)
	}
	by := gwasByRSID(fs)
	f := by["rs1"]
	if f.Source != SourceGWAS || f.Label != "Association" || f.Summary != "height" || f.Gene != "Grs1" || f.RiskAllele != "G" ||
		f.ReportedAllele != "G" || f.Strand != "as reported" ||
		f.Copies != 1 || f.Zygosity != "heterozygous" || f.Genotype != "A/G" || f.Studies != 3 || f.PValue != "1E-10" ||
		f.Citation != "Doe J, Nature, 2017" || f.PubMedID != "42" || f.RiskAlleleAF == nil || *f.RiskAlleleAF != 0.3 ||
		f.URL != "https://www.ebi.ac.uk/gwas/variants/rs1" || f.Chromosome != "1" {
		t.Errorf("finding = %+v", f)
	}
	if by["rs2"].Zygosity != "homozygous" || by["rs6"].Zygosity != "homozygous or hemizygous" {
		t.Errorf("zygosity: %q, %q", by["rs2"].Zygosity, by["rs6"].Zygosity)
	}
	if by["rs2"].Importance <= f.Importance {
		t.Errorf("importance: %v vs %v", by["rs2"].Importance, f.Importance)
	}
}

func TestGWASImportanceHasNoCap(t *testing.T) {
	prev := gwasImportance(7.3)
	for _, m := range []float64{8, 20, 100, 200, 300, 500, 1000} {
		got := gwasImportance(m)
		if got <= prev || got >= 0.8 {
			t.Errorf("gwasImportance(%v) = %v, previous %v", m, got, prev)
		}
		prev = got
	}
}

func TestGWASIDIsStable(t *testing.T) {
	a, b := gwasAssoc("rs1", "G", "Body height", 12), gwasAssoc("rs1", "G", "body HEIGHT", 50)
	if gwasID(&a) != gwasID(&b) || !strings.HasPrefix(gwasID(&a), "gwas:rs1-G-") {
		t.Errorf("ids: %s, %s", gwasID(&a), gwasID(&b))
	}
	c := gwasAssoc("rs1", "G", "asthma", 12)
	if gwasID(&a) == gwasID(&c) {
		t.Error("different traits must have different ids")
	}
}

// The catalog reports some risk alleles on the minus strand. A heterozygous
// call shows the site's two alleles, which tells the strand.
func TestGWASStrand(t *testing.T) {
	g := testGenome(t,
		"rs1\t1\t1\tAG", // reported T: not A or G, so minus strand; T is A on the plus strand, one copy
		"rs2\t2\t2\tAA", // reported T: an A/T site with no copies, or two copies on the minus strand; unclear
		"rs3\t3\t3\tCG", // reported G: in the call, taken as reported, even though C/G sites are ambiguous
		"rs4\t4\t4\tCC", // reported T: complement A is not in the call, no copies either way
		"rs5\t5\t5\tAT", // reported A at an A/T site: one copy whichever the strand
	)
	gw := []gwas.Association{
		gwasAssoc("rs1", "T", "height", 12),
		gwasAssoc("rs2", "T", "height", 12),
		gwasAssoc("rs3", "G", "height", 12),
		gwasAssoc("rs4", "T", "height", 12),
		gwasAssoc("rs5", "A", "height", 12),
	}
	fs, chk := Build(g, nil, nil, gw)
	if got := rsids(fs); got != "rs1,rs3,rs5" {
		t.Fatalf("findings = %s", got)
	}
	if chk.GWASConverted != 1 || chk.GWASUnclear != 1 {
		t.Errorf("check = %+v", chk)
	}
	by := gwasByRSID(fs)
	if f := by["rs1"]; f.RiskAllele != "A" || f.ReportedAllele != "T" || f.Strand != "converted" || f.Copies != 1 {
		t.Errorf("converted = %+v", f)
	}
	if f := by["rs3"]; f.RiskAllele != "G" || f.Strand != "as reported" || f.Copies != 1 {
		t.Errorf("rs3 = %+v", f)
	}
	// The ID keeps the reported allele, so it does not depend on the genome.
	a := gwasAssoc("rs1", "T", "height", 12)
	if by["rs1"].ID != gwasID(&a) {
		t.Errorf("id = %s", by["rs1"].ID)
	}
}

func TestGWASRanksBelowOtherSources(t *testing.T) {
	g := testGenome(t, "rs1\t1\t1\tAG", "rs2\t2\t2\tGG", "rs4244285\t10\t3\tAG")
	cv := []clinvar.Record{rec(2, "rs2", "2", "A", "G", clinvar.Other, 0)}
	gw := []gwas.Association{gwasAssoc("rs1", "G", "height", 4000)}
	fs, _ := Build(g, cv, []clinpgx.Annotation{pgxAnnotation()}, gw)
	if len(fs) != 3 || fs[2].Source != SourceGWAS {
		t.Fatalf("order = %v", ids(fs))
	}
}

func TestFilterWithGWAS(t *testing.T) {
	g := testGenome(t, "rs1\t1\t1\tAG", "rs2\t2\t2\tGG", "rs4244285\t10\t3\tAG")
	cv := []clinvar.Record{rec(2, "rs2", "2", "A", "G", clinvar.Risk, 1)}
	gw := []gwas.Association{gwasAssoc("rs1", "G", "Body height", 12)}
	fs, _ := Build(g, cv, []clinpgx.Annotation{pgxAnnotation()}, gw)
	cases := []struct {
		name string
		f    Filter
		want string
	}{
		{"source", Filter{Source: "gwas"}, "rs1"},
		{"class limits to ClinVar", Filter{Classes: []string{"risk"}}, "rs2"},
		{"class with no match", Filter{Classes: []string{"pathogenic"}}, ""},
		{"level limits to ClinPGx", Filter{Levels: []string{"1A"}}, "rs4244285"},
		{"class and level together", Filter{Classes: []string{"risk"}, Levels: []string{"1A"}}, "rs2,rs4244285"},
		{"stars limit to ClinVar", Filter{MinStars: 1}, "rs2"},
		{"zygosity heterozygous", Filter{Zygosity: "heterozygous"}, "rs1"},
		{"zygosity homozygous", Filter{Zygosity: "homozygous"}, "rs2"},
		{"hide rare keeps the rest", Filter{HideRare: true}, "rs1,rs4244285"},
		{"query trait", Filter{Query: "body HEIGHT"}, "rs1"},
	}
	for _, c := range cases {
		if got := rsids(c.f.Apply(fs)); got != c.want {
			t.Errorf("%s: got %q, want %q", c.name, got, c.want)
		}
	}
	if s := Summarize(fs, g, Check{}); s.GWAS != 1 || s.ClinVar != 1 || s.ClinPGx != 1 || s.Findings != 3 {
		t.Errorf("stats = %+v", s)
	}
}

func recWithIDs(id int64, rsid, chrom string, class clinvar.Class, ids ...string) clinvar.Record {
	r := rec(id, rsid, chrom, "A", "G", class, 2)
	r.Genes = []string{"HBB"}
	r.ConditionIDs = [][]string{ids}
	return r
}

func TestInheritanceImplication(t *testing.T) {
	ref := &Reference{
		Inheritance: map[string][]string{"C1": {"AR"}, "C2": {"AD"}, "C3": {"AR", "AD"}, "C4": {"XLR"}},
	}
	for _, tc := range []struct {
		name   string
		genome string
		chrom  string
		class  clinvar.Class
		medgen string
		want   string
	}{
		{"one copy, recessive", "AG", "1", clinvar.Pathogenic, "C1", ImplCarrier},
		{"two copies, recessive", "GG", "1", clinvar.Pathogenic, "C1", ImplMayBeAffected},
		{"one copy, dominant", "AG", "1", clinvar.LikelyPathogenic, "C2", ImplMayBeAffected},
		{"one copy, both modes", "AG", "1", clinvar.Pathogenic, "C3", ""},
		{"X-linked", "AG", "1", clinvar.Pathogenic, "C4", ""},
		{"unknown condition", "AG", "1", clinvar.Pathogenic, "C9", ""},
		{"X chromosome", "AG", "X", clinvar.Pathogenic, "C1", ""},
		{"risk factor says nothing", "AG", "1", clinvar.Risk, "C1", ""},
	} {
		t.Run(tc.name, func(t *testing.T) {
			g := testGenome(t, "rs1\t"+tc.chrom+"\t1\t"+tc.genome)
			r := recWithIDs(1, "rs1", tc.chrom, tc.class, "MedGen:"+tc.medgen)
			fs, _ := BuildWith(g, []clinvar.Record{r}, nil, nil, ref)
			if len(fs) != 1 || fs[0].Implication != tc.want {
				t.Fatalf("implication = %+v, want %q", fs, tc.want)
			}
		})
	}
}

func TestInheritanceLabelsAndClinGen(t *testing.T) {
	cur := clingen.Curation{Gene: "HBB", MondoID: "MONDO:1", Disease: "d", MOI: "AR", Classification: "Disputed", URL: "https://x"}
	g := testGenome(t, "rs1\t1\t1\tAG")
	r := recWithIDs(1, "rs1", "1", clinvar.Pathogenic, "MONDO:MONDO:1", "MedGen:C404")

	// Only ClinGen is downloaded: its mode of inheritance is used.
	ref := &Reference{Validity: map[string]clingen.Curation{clingen.Key("HBB", "MONDO:1"): cur}}
	fs, _ := BuildWith(g, []clinvar.Record{r}, nil, nil, ref)
	f := fs[0]
	if strings.Join(f.Inheritance, ",") != "Autosomal recessive" || f.Implication != ImplCarrier ||
		len(f.Validity) != 1 || f.Validity[0].Classification != "Disputed" || f.Validity[0].MOI != "Autosomal recessive" {
		t.Errorf("clingen only: %+v", f)
	}

	// MedGen wins over ClinGen when it knows the condition.
	ref.Inheritance = map[string][]string{"C404": {"AD"}}
	fs, _ = BuildWith(g, []clinvar.Record{r}, nil, nil, ref)
	if strings.Join(fs[0].Inheritance, ",") != "Autosomal dominant" || fs[0].Implication != ImplMayBeAffected {
		t.Errorf("both: %+v", fs[0])
	}

	// A different gene at the same disease ID does not match.
	r.Genes = []string{"OTHER"}
	fs, _ = BuildWith(g, []clinvar.Record{r}, nil, nil, ref)
	if len(fs[0].Validity) != 0 {
		t.Errorf("validity for another gene: %+v", fs[0].Validity)
	}

	// Records without condition IDs, and no reference at all, get nothing.
	plain := rec(1, "rs1", "1", "A", "G", clinvar.Pathogenic, 2)
	for _, ref := range []*Reference{ref, nil} {
		fs, _ = BuildWith(g, []clinvar.Record{plain}, nil, nil, ref)
		if len(fs[0].Inheritance) != 0 || fs[0].Implication != "" || len(fs[0].Validity) != 0 {
			t.Errorf("plain record: %+v", fs[0])
		}
	}
}

func TestTraitCategoriesAndFilter(t *testing.T) {
	g := testGenome(t, "rs1\t1\t1\tAG", "rs2\t2\t2\tAG", "rs3\t3\t3\tAG")
	gw := []gwas.Association{
		gwasAssoc("rs1", "G", "Height", 12),
		gwasAssoc("rs2", "G", "asthma, height", 12), // two ontology terms joined by the catalog
		gwasAssoc("rs3", "G", "unmapped trait", 12),
	}
	ref := &Reference{Categories: map[string][]string{
		"height": {"Body measurement", "Other measurement"},
		"asthma": {"Respiratory disease"},
	}}
	fs, _ := BuildWith(g, nil, nil, gw, ref)
	by := gwasByRSID(fs)
	if got := strings.Join(by["rs1"].TraitCategories, ","); got != "Body measurement,Other measurement" {
		t.Errorf("rs1 = %q", got)
	}
	if got := strings.Join(by["rs2"].TraitCategories, ","); got != "Respiratory disease,Body measurement,Other measurement" {
		t.Errorf("rs2 = %q", got)
	}
	if len(by["rs3"].TraitCategories) != 0 {
		t.Errorf("rs3 = %v", by["rs3"].TraitCategories)
	}
	if got := rsids(Filter{Category: "Body measurement"}.Apply(fs)); got != "rs1,rs2" {
		t.Errorf("category filter = %s", got)
	}
	st := Summarize(fs, g, Check{})
	if len(st.TraitCategories) != 3 || st.TraitCategories[0].Count != 2 {
		t.Errorf("category counts = %+v", st.TraitCategories)
	}
}
