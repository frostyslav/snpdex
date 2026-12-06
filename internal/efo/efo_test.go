package efo

import (
	"strings"
	"testing"
)

const sample = "Disease trait\tEFO term\tEFO URI\tParent term\tParent URI\n" +
	"Cervical cancer (PheCode 180.1)\tcervical cancer\thttp://x/1\tCancer\thttp://x/2\n" +
	"LDL cholesterol\tLDL cholesterol measurement\thttp://x/3\tLipid or lipoprotein measurement\thttp://x/4\n" +
	"LDL cholesterol\tLDL cholesterol measurement\thttp://x/3\tOther measurement\thttp://x/5\n" +
	"LDL cholesterol\tLDL cholesterol measurement\thttp://x/3\tOther measurement\thttp://x/5\n" +
	"No parent\tsome term\thttp://x/6\t\t\n"

func TestParse(t *testing.T) {
	got, err := Parse(strings.NewReader(sample))
	if err != nil {
		t.Fatal(err)
	}
	want := map[Mapping]bool{
		{"cervical cancer (phecode 180.1)", "Cancer"}:                       true,
		{"cervical cancer", "Cancer"}:                                       true,
		{"ldl cholesterol", "Lipid or lipoprotein measurement"}:             true,
		{"ldl cholesterol measurement", "Lipid or lipoprotein measurement"}: true,
		{"ldl cholesterol", "Other measurement"}:                            true,
		{"ldl cholesterol measurement", "Other measurement"}:                true,
	}
	if len(got) != len(want) {
		t.Fatalf("got %d mappings %v, want %d", len(got), got, len(want))
	}
	for _, m := range got {
		if !want[m] {
			t.Errorf("unexpected mapping %+v", m)
		}
	}
}

func TestParseRejectsOtherFiles(t *testing.T) {
	for name, in := range map[string]string{
		"empty":         "",
		"wrong columns": "a\tb\tc\n1\t2\t3\n",
		"header only":   "Disease trait\tEFO term\tEFO URI\tParent term\tParent URI\n",
	} {
		if _, err := Parse(strings.NewReader(in)); err == nil {
			t.Errorf("%s: want an error", name)
		}
	}
}
