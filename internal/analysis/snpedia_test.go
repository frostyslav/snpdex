package analysis

import (
	"testing"

	"github.com/frostyslav/snpdex/internal/clinpgx"
	"github.com/frostyslav/snpdex/internal/clinvar"
	"github.com/frostyslav/snpdex/internal/gwas"
	"github.com/frostyslav/snpdex/internal/snpedia"
)

func rating(rsid, a1, a2, orientation string, magnitude float64) snpedia.Genotype {
	return snpedia.Genotype{RSID: rsid, A1: a1, A2: a2, Magnitude: magnitude, Repute: "Bad",
		Summary: "summary " + rsid, Gene: "G" + rsid, Orientation: orientation}
}

func snpediaByRSID(fs []Finding) map[string]Finding {
	m := map[string]Finding{}
	for _, f := range fs {
		if f.Source == SourceSNPedia {
			m[f.RSID] = f
		}
	}
	return m
}

func TestSNPediaStrand(t *testing.T) {
	g := testGenome(t,
		"rs1\t1\t1\tAG", // SNPedia minus, no ClinVar: C;T is G;A on the plus strand
		"rs2\t2\t2\tAG", // SNPedia plus: A;G as written
		"rs3\t3\t3\tAG", // SNPedia says minus, but ClinVar lists A and G: ClinVar wins, as written
		"rs4\t4\t4\tTT", // A/T site, ClinVar cannot tell, SNPedia minus: A;A is T;T
		"rs5\t5\t5\tAA", // A/T site, SNPedia minus: A;A is T;T, the person has A;A
		"rs6\t6\t6\tAG", // ClinVar lists C and T only: the call does not fit, SNPedia plus: no row for A;G
		"rs7\t7\t7\tCT", // ClinVar lists C and T, SNPedia says plus but its alleles are G and A: complement fits
		"rs8\t8\t8\tAG", // no orientation: as written
	)
	ref := &Reference{SNPedia: []snpedia.Genotype{
		rating("rs1", "C", "T", "minus", 2),
		rating("rs2", "A", "G", "plus", 3),
		rating("rs3", "A", "G", "minus", 4),
		rating("rs4", "A", "A", "minus", 1),
		rating("rs5", "A", "A", "minus", 1),
		rating("rs6", "C", "T", "plus", 1),
		rating("rs7", "A", "G", "plus", 5),
		rating("rs8", "A", "G", "", 1),
	}}
	cv := []clinvar.Record{
		rec(3, "rs3", "3", "A", "G", clinvar.Risk, 1),
		rec(4, "rs4", "4", "A", "T", clinvar.Risk, 1),
		rec(6, "rs6", "6", "C", "T", clinvar.Risk, 1),
		rec(7, "rs7", "7", "C", "T", clinvar.Risk, 1),
	}
	fs, _ := BuildWith(g, cv, nil, nil, ref)
	by := snpediaByRSID(fs)

	type want struct{ strand, basis, reported string }
	for rsid, w := range map[string]want{
		"rs1": {"converted", "orientation", "C/T"},
		"rs2": {"as reported", "orientation", ""},
		"rs3": {"as reported", "clinvar", ""},
		"rs4": {"converted", "orientation", "A/A"},
		"rs7": {"converted", "clinvar", "A/G"},
		"rs8": {"as reported", "assumed", ""},
	} {
		f, ok := by[rsid] // rs4: the call is T/T and the rating A;A converts to T;T
		if !ok {
			t.Errorf("%s: no finding", rsid)
			continue
		}
		if f.Strand != w.strand || f.StrandBasis != w.basis || f.ReportedGenotype != w.reported {
			t.Errorf("%s: strand %q basis %q reported %q, want %+v", rsid, f.Strand, f.StrandBasis, f.ReportedGenotype, w)
		}
	}
	// rs5: the call A/A is not T/T, which is what the minus-strand rating means.
	// rs6: SNPedia says C;T and the person has A/G.
	for _, rsid := range []string{"rs5", "rs6"} {
		if _, ok := by[rsid]; ok {
			t.Errorf("%s: unexpected finding %+v", rsid, by[rsid])
		}
	}
	if len(by) != 6 {
		t.Errorf("findings = %v", ids(fs))
	}
}

func TestSNPediaFindingDetails(t *testing.T) {
	g := testGenome(t, "rs1801133\t1\t11796321\tAG", "rs7\t7\t7\tGG", "rs8\t8\t8\t--", "rs9\t9\t9\tAA")
	ref := &Reference{SNPedia: []snpedia.Genotype{
		rating("rs1801133", "A", "G", "plus", 2.2),
		rating("rs7", "G", "G", "plus", 10),
		rating("rs8", "G", "G", "plus", 3), // no-call
		rating("rs9", "A", "G", "plus", 3), // other genotype
		rating("rs9", "A", "C", "plus", 3),
	}}
	fs, chk := BuildWith(g, nil, nil, nil, ref)
	if got := ids(fs); got != "snpedia:rs1801133-AG,snpedia:rs7-GG" {
		t.Fatalf("findings = %s", got)
	}
	if chk != (Check{}) {
		t.Errorf("check = %+v", chk)
	}
	f := snpediaByRSID(fs)["rs1801133"]
	if f.Magnitude != 2.2 || f.Repute != "Bad" || f.Summary != "summary rs1801133" || f.Gene != "Grs1801133" ||
		f.Zygosity != "heterozygous" || f.Genotype != "A/G" || f.Chromosome != "1" || f.Position != 11796321 ||
		f.Label != "Magnitude 2.2" || f.URL != "https://www.snpedia.com/index.php/Rs1801133" {
		t.Errorf("finding = %+v", f)
	}
	if hom := snpediaByRSID(fs)["rs7"]; hom.Zygosity != "homozygous" {
		t.Errorf("zygosity = %q", hom.Zygosity)
	}
}

func TestSNPediaWithoutRatingsAddsNothing(t *testing.T) {
	g := testGenome(t, "rs1\t1\t1\tAG")
	for _, ref := range []*Reference{nil, {}, {SNPedia: []snpedia.Genotype{}}} {
		if fs, _ := BuildWith(g, nil, nil, nil, ref); len(fs) != 0 {
			t.Errorf("findings = %v", ids(fs))
		}
	}
}

func TestSNPediaRanksBelowOtherSourcesAndIsCounted(t *testing.T) {
	g := testGenome(t, "rs1\t1\t1\tAG", "rs2\t2\t2\tGG", "rs3\t3\t3\tAG", "rs4244285\t10\t3\tAG")
	cv := []clinvar.Record{rec(2, "rs2", "2", "A", "G", clinvar.Other, 0)}
	gw := []gwas.Association{gwasAssoc("rs1", "G", "height", 0)} // the lowest a GWAS finding ranks
	ref := &Reference{SNPedia: []snpedia.Genotype{rating("rs3", "A", "G", "plus", 1000)}}
	fs, chk := BuildWith(g, cv, []clinpgx.Annotation{pgxAnnotation()}, gw, ref)
	if len(fs) != 4 || fs[3].Source != SourceSNPedia {
		t.Fatalf("order = %v", ids(fs))
	}
	if im := fs[3].Importance; im > 0.3 || im <= 0 {
		t.Errorf("importance = %v, want below the lowest GWAS finding (0.3)", im)
	}
	if low, high := snpediaImportance(0), snpediaImportance(5); low >= high {
		t.Errorf("importance does not grow with magnitude: %v, %v", low, high)
	}
	s := Summarize(fs, g, chk)
	if s.SNPedia != 1 || s.GWAS != 1 || s.ClinVar != 1 || s.ClinPGx != 1 || s.Findings != 4 {
		t.Errorf("stats = %+v", s)
	}
	got := Filter{Source: SourceSNPedia}.Apply(fs)
	if len(got) != 1 || got[0].RSID != "rs3" {
		t.Errorf("source filter = %v", ids(got))
	}
	if got := (Filter{Zygosity: "heterozygous"}).Apply(fs); !contains(got, "snpedia:rs3-AG") {
		t.Errorf("zygosity filter drops SNPedia: %v", ids(got))
	}
	if got := (Filter{Query: "summary rs3"}).Apply(fs); len(got) != 1 {
		t.Errorf("query = %v", ids(got))
	}
}

func contains(fs []Finding, id string) bool {
	for _, f := range fs {
		if f.ID == id {
			return true
		}
	}
	return false
}
