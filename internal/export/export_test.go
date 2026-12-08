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
		{Source: analysis.SourceGWAS, RSID: "rs100", Gene: "MAPK10", Chromosome: "4", Genotype: "A/C", Label: "Association",
			Summary: "breast carcinoma", RiskAllele: "C", PValue: "4E-12", Effect: "1.2 [1.1-1.3]", Studies: 2,
			Citation: "Doe J, Nature, 2017", URL: "https://www.ebi.ac.uk/gwas/variants/rs100"},
	}
}

func TestGWASDetailsMarkConvertedStrand(t *testing.T) {
	f := analysis.Finding{Source: analysis.SourceGWAS, RiskAllele: "A", ReportedAllele: "T", Strand: "converted", PValue: "1E-9", Studies: 1}
	if got := gwasDetails(&f); got != "risk allele A (reported as T on the minus strand), p=1E-9, 1 study" {
		t.Errorf("details = %q", got)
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
	if len(recs) != 4 || len(recs[0]) != len(Header) {
		t.Fatalf("records = %d x %d", len(recs), len(recs[0]))
	}
	cv, pgx := recs[1], recs[2]
	if cv[0] != "ClinVar" || cv[4] != "5248232" || cv[8] != "Sickle cell anemia; caf\u00e9 <b>&" || cv[10] != "3" || cv[11] != "no" {
		t.Errorf("clinvar row = %v", cv)
	}
	if pgx[0] != "ClinPGx" || pgx[8] != "clopidogrel" || pgx[10] != "" || pgx[11] != "" {
		t.Errorf("clinpgx row = %v", pgx)
	}
	gw := recs[3]
	if gw[0] != "GWAS Catalog" || gw[8] != "breast carcinoma" || gw[10] != "" || gw[11] != "" ||
		gw[9] != "risk allele C, p=4E-12, effect 1.2 [1.1-1.3], 2 studies; Doe J, Nature, 2017" {
		t.Errorf("gwas row = %q", gw)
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
			if !strings.Contains(s, "caf\u00e9 &lt;b&gt;&amp;") || !strings.Contains(s, `<v>5248232</v>`) || !strings.Contains(s, `ref="A1:M4"`) {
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

func TestClinVarDetailsIncludeInheritanceAndValidity(t *testing.T) {
	f := analysis.Finding{ReviewStatus: "criteria provided, single submitter", Inheritance: []string{"Autosomal recessive"},
		Implication: analysis.ImplCarrier, Validity: []analysis.Validity{{Gene: "HBB", Classification: "Definitive"}}}
	want := "criteria provided, single submitter; Autosomal recessive, one copy: carrier; ClinGen: HBB Definitive"
	if got := clinvarDetails(&f); got != want {
		t.Errorf("details = %q, want %q", got, want)
	}
	if got := clinvarDetails(&analysis.Finding{ReviewStatus: "x"}); got != "x" {
		t.Errorf("plain details = %q", got)
	}
}
func TestSNPediaRow(t *testing.T) {
	f := analysis.Finding{Source: analysis.SourceSNPedia, RSID: "rs1", Label: "Magnitude 2.2", Summary: "a summary", Magnitude: 2.2, Repute: "Bad",
		Strand: "converted", StrandBasis: "clinvar", ReportedGenotype: "C/T", URL: "https://www.snpedia.com/index.php/Rs1"}
	cells := row(&f)
	if cells[0].text != "SNPedia" || cells[6].text != "Magnitude 2.2" || cells[8].text != "a summary" {
		t.Errorf("row = %+v", cells)
	}
	want := "magnitude 2.2, Bad; strand converted (SNPedia writes C/T on the minus strand; decided from ClinVar's alleles); source: SNPedia, CC BY-NC-SA 3.0"
	if got := snpediaDetails(&f); got != want {
		t.Errorf("details = %q, want %q", got, want)
	}
	plain := analysis.Finding{Magnitude: 3, StrandBasis: "assumed", Strand: "as reported"}
	if got := snpediaDetails(&plain); got != "magnitude 3; SNPedia gives no strand, plus strand assumed; source: SNPedia, CC BY-NC-SA 3.0" {
		t.Errorf("plain details = %q", got)
	}
}
