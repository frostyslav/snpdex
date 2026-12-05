package clinpgx

import (
	"archive/zip"
	"bytes"
	"os"
	"strings"
	"testing"
)

const annTSV = "Clinical Annotation ID\tVariant/Haplotypes\tGene\tLevel of Evidence\tLevel Override\tPhenotype Category\tDrug(s)\tPhenotype(s)\tURL\n" +
	"1\trs4244285\tCYP2C19\t1A\t\tEfficacy;Toxicity\tclopidogrel\tAcute coronary syndrome\thttps://www.clinpgx.org/clinicalAnnotation/1\n" +
	"2\tCYP2D6*1, CYP2D6*4\tCYP2D6\t1A\t\tMetabolism/PK\tcodeine\t\thttps://example/2\n" +
	"3\trs9923231\tVKORC1\t1A\t\tDosage\twarfarin\t\thttps://example/3\n" +
	"4\trs1\tX\t3\t\tOther\tx\t\thttps://example/4\n"

const allelesTSV = "Clinical Annotation ID\tGenotype/Allele\tAnnotation Text\tAllele Function\n" +
	"1\tAA\tPatients with the AA genotype may have reduced response to clopidogrel.\t\n" +
	"1\tAG\tPatients with the AG genotype may have reduced response.\t\n" +
	"1\tGG\tPatients with the GG genotype may have normal response.\t\n" +
	"2\t*1/*4\tnot an rsID\t\n" +
	"3\tCT\tlower dose\t\n" +
	"3\tdel/del\tnot callable\t\n"

func buildZip(t *testing.T, files map[string]string) []byte {
	t.Helper()
	var b bytes.Buffer
	zw := zip.NewWriter(&b)
	for name, body := range files {
		w, err := zw.Create(name)
		if err != nil {
			t.Fatal(err)
		}
		if _, err := w.Write([]byte(body)); err != nil {
			t.Fatal(err)
		}
	}
	if err := zw.Close(); err != nil {
		t.Fatal(err)
	}
	return b.Bytes()
}

func TestReadZip(t *testing.T) {
	data := buildZip(t, map[string]string{
		"clinical_annotations.tsv": annTSV,
		"clinical_ann_alleles.tsv": allelesTSV,
		"CREATED_2025-07-05.txt":   "",
	})
	rel, err := ReadZip(bytes.NewReader(data), int64(len(data)))
	if err != nil {
		t.Fatal(err)
	}
	if rel.Created != "2025-07-05" || rel.Skipped != 1 {
		t.Errorf("release = %+v", rel)
	}
	// rs1 has no genotype rows, so only two annotations remain.
	if len(rel.Annotations) != 2 {
		t.Fatalf("annotations = %d", len(rel.Annotations))
	}
	a := rel.Annotations[0]
	if a.RSID != "rs4244285" || a.Gene != "CYP2C19" || a.Level != "1A" || len(a.Genotypes) != 3 ||
		strings.Join(a.Categories, ",") != "Efficacy,Toxicity" || a.Drugs[0] != "clopidogrel" {
		t.Errorf("annotation = %+v", a)
	}
}

func TestReadZipMissingFile(t *testing.T) {
	data := buildZip(t, map[string]string{"clinical_annotations.tsv": annTSV})
	if _, err := ReadZip(bytes.NewReader(data), int64(len(data))); err == nil || !strings.Contains(err.Error(), "clinical_ann_alleles.tsv") {
		t.Errorf("err = %v", err)
	}
	if _, err := ReadZip(bytes.NewReader([]byte("nope")), 4); err == nil {
		t.Error("want an error for a non-zip file")
	}
}

func TestCanonical(t *testing.T) {
	for in, want := range map[string]string{"AG": "AG", "GA": "AG", "tc": "CT", "A": "AA", "C/T": "CT"} {
		if got, ok := Canonical(in); !ok || got != want {
			t.Errorf("Canonical(%q) = %q %v, want %q", in, got, ok, want)
		}
	}
	for _, in := range []string{"del/del", "A/del", "CTT/CTT", "*1/*4", "", "AN"} {
		if _, ok := Canonical(in); ok {
			t.Errorf("Canonical(%q) should fail", in)
		}
	}
}

func TestLevelRank(t *testing.T) {
	if LevelRank("1A") != 0 || LevelRank("4") != 5 || LevelRank("x") != 6 || LevelRank("2B") >= LevelRank("3") {
		t.Error("level ranks out of order")
	}
}

// TestRealRelease parses a downloaded clinicalAnnotations.zip when
// SNPDEX_CLINPGX_ZIP points to one.
func TestRealRelease(t *testing.T) {
	p := os.Getenv("SNPDEX_CLINPGX_ZIP")
	if p == "" {
		t.Skip("set SNPDEX_CLINPGX_ZIP to a clinicalAnnotations.zip to run")
	}
	data, err := os.ReadFile(p)
	if err != nil {
		t.Fatal(err)
	}
	rel, err := ReadZip(bytes.NewReader(data), int64(len(data)))
	if err != nil {
		t.Fatal(err)
	}
	callable := 0
	for _, a := range rel.Annotations {
		for _, g := range a.Genotypes {
			if _, ok := Canonical(g.Genotype); ok {
				callable++
			}
		}
	}
	t.Logf("created %s, %d annotations, %d skipped, %d callable genotype rows", rel.Created, len(rel.Annotations), rel.Skipped, callable)
	if len(rel.Annotations) < 1000 {
		t.Errorf("only %d annotations", len(rel.Annotations))
	}
}
