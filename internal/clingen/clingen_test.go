package clingen

import (
	"strings"
	"testing"
)

const sample = `"CLINGEN GENE DISEASE VALIDITY CURATIONS","","","","","","","","",""
"FILE CREATED: 2026-12-06","","","","","","","","",""
"+++++++++++","++++++++++++++","+++++++++++++","++++++++++++++++++","+++++++++","+++++++++","++++++++++++++","+++++++++++++","+++++++++++++++++++","+++++++++++++++++++"
"GENE SYMBOL","GENE ID (HGNC)","DISEASE LABEL","DISEASE ID (MONDO)","MOI","SOP","CLASSIFICATION","ONLINE REPORT","CLASSIFICATION DATE","GCEP"
"+++++++++++","++++++++++++++","+++++++++++++","++++++++++++++++++","+++++++++","+++++++++","++++++++++++++","+++++++++++++","+++++++++++++++++++","+++++++++++++++++++"
"AARS1","HGNC:20","Charcot-Marie-Tooth disease axonal type 2N","MONDO:0013212","AD","SOP10","Definitive","https://example.org/1","2024-03-14T16:00:00.000Z","CMT panel"
"ABCA3","HGNC:33","interstitial lung disease","MONDO:0012582","AR","SOP10","Disputed","https://example.org/2","2022-04-18T16:00:00.000Z","Lung panel"
"XYZ1","HGNC:1","some disease","MONDO:0000001","SD","SOP10","Limited","https://example.org/3","2021-01-01T00:00:00.000Z","Panel"
"XYZ2","HGNC:2","no mondo","","AD","SOP10","Limited","https://example.org/4","2021-01-01T00:00:00.000Z","Panel"
`

func TestParse(t *testing.T) {
	got, err := Parse(strings.NewReader(sample))
	if err != nil {
		t.Fatal(err)
	}
	if len(got) != 3 {
		t.Fatalf("got %d curations, want 3: %+v", len(got), got)
	}
	want := Curation{"AARS1", "Charcot-Marie-Tooth disease axonal type 2N", "MONDO:0013212", "AD", "Definitive", "https://example.org/1", "2024-03-14"}
	if got[0] != want {
		t.Errorf("got %+v, want %+v", got[0], want)
	}
	if got[1].MOI != "AR" || got[1].Classification != "Disputed" {
		t.Errorf("got %+v", got[1])
	}
	if got[2].MOI != "" {
		t.Errorf("semidominant should have no mode, got %q", got[2].MOI)
	}
}

func TestParseRejectsOtherFiles(t *testing.T) {
	for name, in := range map[string]string{
		"empty":      "",
		"no header":  "a,b,c\n1,2,3\n",
		"no rows":    `"GENE SYMBOL","DISEASE LABEL","DISEASE ID (MONDO)","MOI","CLASSIFICATION"` + "\n",
		"no columns": `"GENE SYMBOL","X"` + "\n" + `"A","B"` + "\n",
	} {
		if _, err := Parse(strings.NewReader(in)); err == nil {
			t.Errorf("%s: want an error", name)
		}
	}
}

func TestCreated(t *testing.T) {
	if got := Created([]byte(sample)); got != "2026-12-06" {
		t.Errorf("got %q", got)
	}
	if got := Created([]byte("nothing")); got != "" {
		t.Errorf("got %q", got)
	}
}
