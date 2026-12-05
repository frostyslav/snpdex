package analysis

import (
	"sort"
	"strings"
	"testing"

	"github.com/frostyslav/snpdex/internal/clinpgx"
	"github.com/frostyslav/snpdex/internal/clinvar"
	"github.com/frostyslav/snpdex/internal/genome"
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
	fs, chk := Build(g, cv, nil)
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
	fs, _ := Build(g, []clinvar.Record{common, rare, unknown}, nil)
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
	fs, _ := Build(g, nil, []clinpgx.Annotation{pgxAnnotation()})
	if len(fs) != 1 {
		t.Fatalf("findings = %d", len(fs))
	}
	f := fs[0]
	if f.Source != SourceClinPGx || f.Summary != "intermediate text" || f.Label != "Level 1A" || f.Genotype != "A/G" || len(f.Others) != 3 {
		t.Errorf("finding = %+v", f)
	}
	// No-calls and genotypes without a statement produce nothing.
	for _, gt := range []string{"--", "CC"} {
		fs, _ := Build(testGenome(t, "rs4244285\t10\t1\t"+gt), nil, []clinpgx.Annotation{pgxAnnotation()})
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
	fs, chk := Build(g, cv, nil)
	if len(fs) != 0 || chk.Checked != 0 {
		t.Errorf("findings=%v check=%+v", ids(fs), chk)
	}
}

func TestFilter(t *testing.T) {
	g := testGenome(t, "rs1\t1\t1\tAG", "rs2\t2\t2\tGG", "rs4244285\t10\t3\tAG")
	cv := []clinvar.Record{rec(1, "rs1", "1", "A", "G", clinvar.Pathogenic, 3), rec(2, "rs2", "2", "A", "G", clinvar.Risk, 1)}
	fs, _ := Build(g, cv, []clinpgx.Annotation{pgxAnnotation()})
	cases := []struct {
		name string
		f    Filter
		want string
	}{
		{"all", Filter{}, "clinpgx:10,clinvar:1,clinvar:2"},
		{"source", Filter{Source: "clinpgx"}, "clinpgx:10"},
		{"class", Filter{Classes: []string{"risk"}}, "clinpgx:10,clinvar:2"},
		{"class and source", Filter{Source: "clinvar", Classes: []string{"risk"}}, "clinvar:2"},
		{"level", Filter{Levels: []string{"3"}}, "clinvar:1,clinvar:2"},
		{"stars", Filter{MinStars: 2}, "clinpgx:10,clinvar:1"},
		{"zygosity", Filter{Zygosity: "homozygous"}, "clinpgx:10,clinvar:2"},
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
	fs, chk := Build(g, cv, []clinpgx.Annotation{pgxAnnotation()})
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
