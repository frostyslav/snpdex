package export

import (
	"archive/zip"
	"bytes"
	"encoding/csv"
	"encoding/xml"
	"errors"
	"io"
	"strings"
	"testing"

	"github.com/frostyslav/snpdex/internal/analysis"
)

func sample() []analysis.Finding {
	return []analysis.Finding{
		{Source: analysis.SourceClinVar, RSID: "rs334", Gene: "HBB", Chromosome: "11", Position: 5248232, Genotype: "A/T",
			Label: "Pathogenic", Zygosity: "heterozygous", Conditions: []string{"Sickle cell anemia", "caf\u00e9 <b>&"},
			ReviewStatus: "=HYPERLINK(\"http://evil\")", Stars: 3, Rare: false, URL: "https://www.ncbi.nlm.nih.gov/clinvar/variation/15333/"},
		{Source: analysis.SourceClinPGx, RSID: "rs4244285", Gene: "CYP2C19", Chromosome: "10", Genotype: "A/G",
			Label: "Level 1A", Drugs: []string{"clopidogrel"}, Summary: "-reduced response", URL: "https://example/1"},
	}
}

func TestWriteCSV(t *testing.T) {
	var b bytes.Buffer
	if err := WriteCSV(&b, sample()); err != nil {
		t.Fatal(err)
	}
	if !strings.HasPrefix(b.String(), "\ufeff") {
		t.Error("missing byte order mark")
	}
	recs, err := csv.NewReader(strings.NewReader(strings.TrimPrefix(b.String(), "\ufeff"))).ReadAll()
	if err != nil {
		t.Fatal(err)
	}
	if len(recs) != 3 || len(recs[0]) != len(Header) {
		t.Fatalf("records = %d x %d", len(recs), len(recs[0]))
	}
	cv, pgx := recs[1], recs[2]
	if cv[0] != "ClinVar" || cv[4] != "5248232" || cv[8] != "Sickle cell anemia; caf\u00e9 <b>&" || cv[10] != "3" || cv[11] != "no" {
		t.Errorf("clinvar row = %v", cv)
	}
	if pgx[0] != "ClinPGx" || pgx[8] != "clopidogrel" || pgx[10] != "" || pgx[11] != "" {
		t.Errorf("clinpgx row = %v", pgx)
	}
	if !strings.HasPrefix(cv[9], "'=") || !strings.HasPrefix(pgx[9], "'-") {
		t.Errorf("formula-like text not neutralized: %q %q", cv[9], pgx[9])
	}
}

func TestWriteXLSXIsValid(t *testing.T) {
	var b bytes.Buffer
	if err := WriteXLSX(&b, sample()); err != nil {
		t.Fatal(err)
	}
	zr, err := zip.NewReader(bytes.NewReader(b.Bytes()), int64(b.Len()))
	if err != nil {
		t.Fatal(err)
	}
	names := map[string]bool{}
	for _, f := range zr.File {
		names[f.Name] = true
		rc, err := f.Open()
		if err != nil {
			t.Fatal(err)
		}
		data, err := io.ReadAll(rc)
		_ = rc.Close()
		if err != nil {
			t.Fatal(err)
		}
		dec := xml.NewDecoder(bytes.NewReader(data))
		for {
			if _, err := dec.Token(); err != nil {
				if !errors.Is(err, io.EOF) {
					t.Errorf("%s: %v", f.Name, err)
				}
				break
			}
		}
		if f.Name == "xl/worksheets/sheet1.xml" {
			s := string(data)
			if !strings.Contains(s, "caf\u00e9 &lt;b&gt;&amp;") || !strings.Contains(s, `<v>5248232</v>`) || !strings.Contains(s, `ref="A1:M3"`) {
				t.Errorf("sheet content wrong:\n%s", s)
			}
			if strings.Contains(s, "<f>") {
				t.Error("sheet contains a formula element")
			}
		}
	}
	for _, n := range []string{"[Content_Types].xml", "_rels/.rels", "xl/workbook.xml", "xl/_rels/workbook.xml.rels", "xl/styles.xml", "xl/worksheets/sheet1.xml"} {
		if !names[n] {
			t.Errorf("missing part %s", n)
		}
	}
}

func TestXMLTextDropsControlCharacters(t *testing.T) {
	if got := xmlText("a\x00b\x1bc<"); got != "abc&lt;" {
		t.Errorf("got %q", got)
	}
}

func TestColName(t *testing.T) {
	for i, want := range map[int]string{0: "A", 25: "Z", 26: "AA", 27: "AB", 701: "ZZ", 702: "AAA"} {
		if got := colName(i); got != want {
			t.Errorf("colName(%d) = %s, want %s", i, got, want)
		}
	}
}

func TestWriteJSONEmpty(t *testing.T) {
	var b bytes.Buffer
	if err := WriteJSON(&b, nil); err != nil || strings.TrimSpace(b.String()) != "[]" {
		t.Errorf("got %q err %v", b.String(), err)
	}
}
