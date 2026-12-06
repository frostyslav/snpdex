package clinvar

import (
	"errors"
	"strings"
	"testing"
)

const vcf = `##fileformat=VCFv4.1
##fileDate=2026-11-29
##reference=GRCh37
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
11	5248232	15333	T	A	.	.	CLNDN=Sickle_cell_anemia|not_provided;CLNREVSTAT=reviewed_by_expert_panel;CLNSIG=Pathogenic;GENEINFO=HBB:3043;RS=334;AF_EXAC=0.00543;AF_TGP=0.01
1	100	2	A	G	.	.	CLNSIG=Benign;CLNREVSTAT=criteria_provided,_single_submitter;RS=1
1	101	3	A	G	.	.	CLNSIG=Uncertain_significance;RS=2
1	102	4	AT	A	.	.	CLNSIG=Pathogenic;RS=3
1	103	5	C	T	.	.	CLNSIG=Pathogenic
19	45411941	17864	T	C	.	.	CLNDN=Alzheimer_disease%2C_late_onset;CLNREVSTAT=no_assertion_criteria_provided;CLNSIG=risk_factor;GENEINFO=APOE:348|APOC1:341;RS=429358
2	200	6	G	A	.	.	CLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Pathogenic_(1)|Uncertain_significance_(3);CLNREVSTAT=criteria_provided,_conflicting_classifications;RS=10
2	201	7	G	A	.	.	CLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Uncertain_significance_(1)|Likely_benign_(2);RS=11
10	96741053	16897	G	A	.	.	CLNSIG=drug_response;CLNREVSTAT=reviewed_by_expert_panel;GENEINFO=CYP2C19:1557;RS=4244285
MT	1555	9	A	G	.	.	CLNSIG=Benign|drug_response;RS=267606617
`

func TestParse(t *testing.T) {
	var got []*Record
	h, c, err := Parse(strings.NewReader(vcf), func(r *Record) error { got = append(got, r); return nil })
	if err != nil {
		t.Fatal(err)
	}
	if h.FileDate != "2026-11-29" || h.Reference != "GRCh37" {
		t.Errorf("header = %+v", h)
	}
	if c.Records != 10 || c.Kept != 5 {
		t.Errorf("counts = %+v", c)
	}
	byRS := map[string]*Record{}
	for _, r := range got {
		byRS[r.RSID] = r
	}
	hbb := byRS["rs334"]
	if hbb == nil || hbb.Class != Pathogenic || hbb.Stars != 3 || hbb.Ref != "T" || hbb.Alt != "A" ||
		strings.Join(hbb.Genes, ",") != "HBB" || strings.Join(hbb.Conditions, "|") != "Sickle cell anemia" ||
		!hbb.HasAF || hbb.MaxAF != 0.01 || hbb.VariationID != 15333 || hbb.Pos != 5248232 {
		t.Errorf("rs334 = %+v", hbb)
	}
	apoe := byRS["rs429358"]
	if apoe == nil || apoe.Class != Risk || apoe.Stars != 0 || apoe.HasAF ||
		strings.Join(apoe.Genes, ",") != "APOE,APOC1" || apoe.Conditions[0] != "Alzheimer disease, late onset" {
		t.Errorf("rs429358 = %+v", apoe)
	}
	if r := byRS["rs10"]; r == nil || r.Class != Conflicting {
		t.Errorf("conflicting with a pathogenic submission should be kept: %+v", r)
	}
	if byRS["rs11"] != nil {
		t.Error("conflicting between benign and uncertain should be dropped")
	}
	if r := byRS["rs4244285"]; r == nil || r.Class != DrugResponse {
		t.Errorf("rs4244285 = %+v", r)
	}
	if r := byRS["rs267606617"]; r == nil || r.Class != DrugResponse || r.Chrom != "MT" {
		t.Errorf("a secondary drug_response classification should be kept: %+v", r)
	}
	for _, id := range []string{"rs1", "rs2", "rs3"} {
		if byRS[id] != nil {
			t.Errorf("%s should be dropped (benign, uncertain or indel)", id)
		}
	}
}

func TestParseRejectsNonVCF(t *testing.T) {
	if _, _, err := Parse(strings.NewReader("hello\n"), func(*Record) error { return nil }); err == nil {
		t.Error("want an error for a file without a header")
	}
	if _, _, err := Parse(strings.NewReader("##x\n"), func(*Record) error { return nil }); err == nil {
		t.Error("want an error for a file without #CHROM")
	}
}

func TestParseStopsOnCallbackError(t *testing.T) {
	stop := errors.New("stop")
	_, c, err := Parse(strings.NewReader(vcf), func(*Record) error { return stop })
	if !errors.Is(err, stop) || c.Kept != 1 {
		t.Errorf("err=%v counts=%+v", err, c)
	}
}

func TestClassify(t *testing.T) {
	cases := []struct {
		sig, conf string
		want      Class
		keep      bool
	}{
		{"Pathogenic", "", Pathogenic, true},
		{"Pathogenic/Likely_pathogenic", "", Pathogenic, true},
		{"Likely_pathogenic", "", LikelyPathogenic, true},
		{"Likely_pathogenic,_low_penetrance", "", Risk, true},
		{"Pathogenic/Likely_pathogenic/Pathogenic,_low_penetrance", "", Pathogenic, true},
		{"Uncertain_significance|risk_factor", "", Risk, true},
		{"Established_risk_allele", "", Risk, true},
		{"protective", "", Protective, true},
		{"Benign", "", "", false},
		{"Likely_benign", "", "", false},
		{"Benign/Likely_benign", "", "", false},
		{"Uncertain_significance", "", "", false},
		{"not_provided", "", "", false},
		{"Conflicting_classifications_of_pathogenicity", "Likely_pathogenic_(1)|Benign_(1)", Conflicting, true},
		{"Conflicting_classifications_of_pathogenicity", "Uncertain_significance_(2)|Benign_(1)", "", false},
	}
	for _, c := range cases {
		got, keep := Classify(c.sig, c.conf)
		if got != c.want || keep != c.keep {
			t.Errorf("Classify(%q, %q) = %q, %v; want %q, %v", c.sig, c.conf, got, keep, c.want, c.keep)
		}
	}
}

func TestStars(t *testing.T) {
	for in, want := range map[string]int{
		"practice_guideline":                                   4,
		"reviewed_by_expert_panel":                             3,
		"criteria_provided,_multiple_submitters,_no_conflicts": 2,
		"criteria_provided,_single_submitter":                  1,
		"criteria_provided,_conflicting_classifications":       1,
		"no_assertion_criteria_provided":                       0,
		"":                                                     0,
	} {
		if got := Stars(in); got != want {
			t.Errorf("Stars(%q) = %d, want %d", in, got, want)
		}
	}
}

func TestConditionIDs(t *testing.T) {
	names, ids := conditions(
		"Retinitis_pigmentosa|not_specified|Retinitis_pigmentosa|Usher_syndrome",
		"MONDO:MONDO:0019200,MedGen:C0035334,OMIM:268000|MedGen:CN169374|MedGen:C0035334|MedGen:C0271097")
	if strings.Join(names, ";") != "Retinitis pigmentosa;Usher syndrome" {
		t.Fatalf("names = %v", names)
	}
	if len(ids) != 2 || strings.Join(ids[0], " ") != "MONDO:MONDO:0019200 MedGen:C0035334 OMIM:268000" || strings.Join(ids[1], " ") != "MedGen:C0271097" {
		t.Errorf("ids = %v", ids)
	}
	// Lists that do not line up give names without IDs, never wrong IDs.
	names, ids = conditions("A|B", "MedGen:C1")
	if len(names) != 2 || len(ids) != 2 || ids[0] != nil || ids[1] != nil {
		t.Errorf("misaligned: %v %v", names, ids)
	}
	if names, ids = conditions("", ""); len(names) != 0 || len(ids) != 0 {
		t.Errorf("empty: %v %v", names, ids)
	}
}
