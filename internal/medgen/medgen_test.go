package medgen

import (
	"bytes"
	"compress/gzip"
	"strings"
	"testing"
)

const sample = "#CUI1|AUI1|STYPE1|REL|CUI2|AUI2|REAL|RUI|SAB|SL|SUPPRESS|\n" +
	"C0000727|A1|AUI|SY|C0000727|A2|permuted_term_of|R1|MSH|MSH|N|\n" +
	"C0000744|A3|AUI|RO|C0441748|A4|inheritance_type_of|R2|OMIM|OMIM|N|\n" +
	"C0000744|A3|AUI|RO|C0441748|A4|inheritance_type_of|R3|OMIM|OMIM|N|\n" +
	"C0001080|A5|AUI|RO|C0443147|A6|inheritance_type_of|R4|OMIM|OMIM|N|\n" +
	"C0001193|A7|AUI|RO|C1853237|A8|inheritance_type_of|R5|OMIM|OMIM|N|\n" + // sporadic: left out
	"C0002000|A9|AUI|RO|C0241764|A0|has_inheritance_type|R6|OMIM|OMIM|N|\n" // other direction: left out

func TestParse(t *testing.T) {
	got, err := Parse(strings.NewReader(sample))
	if err != nil {
		t.Fatal(err)
	}
	want := []Inheritance{{"C0000744", AutosomalRecessive}, {"C0001080", AutosomalDominant}}
	if len(got) != len(want) || got[0] != want[0] || got[1] != want[1] {
		t.Fatalf("got %v, want %v", got, want)
	}
}

func TestParseGzip(t *testing.T) {
	var buf bytes.Buffer
	zw := gzip.NewWriter(&buf)
	_, _ = zw.Write([]byte(sample))
	_ = zw.Close()
	got, err := Parse(&buf)
	if err != nil || len(got) != 2 {
		t.Fatalf("got %v, %v", got, err)
	}
}

func TestParseRejectsOtherFiles(t *testing.T) {
	for name, in := range map[string]string{
		"empty":       "",
		"no header":   "C0000744|A3|AUI|RO|C0441748|A4|inheritance_type_of|R2|OMIM|OMIM|N|\n",
		"no relation": "#CUI1|AUI1|STYPE1|REL|CUI2|AUI2|REAL|RUI|SAB|SL|SUPPRESS|\n",
	} {
		if _, err := Parse(strings.NewReader(in)); err == nil {
			t.Errorf("%s: want an error", name)
		}
	}
}

func TestLabel(t *testing.T) {
	for _, m := range []string{AutosomalDominant, AutosomalRecessive, XLinkedDominant, XLinkedRecessive, XLinked, YLinked, Mitochondrial} {
		if Label(m) == "" {
			t.Errorf("no label for %s", m)
		}
	}
	if Label("??") != "" {
		t.Error("unknown mode has a label")
	}
}
