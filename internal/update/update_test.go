package update

import (
	"archive/zip"
	"bytes"
	"compress/gzip"
	"context"
	"crypto/md5"
	"encoding/hex"
	"errors"
	"net/http"
	"net/http/httptest"
	"os"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/frostyslav/snpdex/internal/catalog"
	"github.com/frostyslav/snpdex/internal/genome"
	"github.com/frostyslav/snpdex/internal/store"
)

const vcf = "##fileDate=20261129\n##reference=GRCh37\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
	"11\t5248232\t15333\tT\tA\t.\t.\tCLNDN=Sickle_cell_anemia;CLNDISDB=MONDO:MONDO:0011382,MedGen:C0002895;CLNREVSTAT=reviewed_by_expert_panel;CLNSIG=Pathogenic;GENEINFO=HBB:3043;RS=334\n" +
	"1\t2\t2\tA\tG\t.\t.\tCLNSIG=Benign;RS=2\n"

func gz(t *testing.T, s string) []byte {
	t.Helper()
	var b bytes.Buffer
	w := gzip.NewWriter(&b)
	if _, err := w.Write([]byte(s)); err != nil {
		t.Fatal(err)
	}
	if err := w.Close(); err != nil {
		t.Fatal(err)
	}
	return b.Bytes()
}

func gzBytes(b []byte) []byte {
	var out bytes.Buffer
	w := gzip.NewWriter(&out)
	_, _ = w.Write(b)
	_ = w.Close()
	return out.Bytes()
}

func pgxZip(t *testing.T) []byte {
	t.Helper()
	var b bytes.Buffer
	zw := zip.NewWriter(&b)
	for name, body := range map[string]string{
		"clinical_annotations.tsv": "Clinical Annotation ID\tVariant/Haplotypes\tGene\tLevel of Evidence\tPhenotype Category\tDrug(s)\tPhenotype(s)\tURL\n" +
			"1\trs4244285\tCYP2C19\t1A\tEfficacy\tclopidogrel\t\thttps://example/1\n",
		"clinical_ann_alleles.tsv": "Clinical Annotation ID\tGenotype/Allele\tAnnotation Text\tAllele Function\n1\tAG\tintermediate\t\n",
		"CREATED_2025-07-05.txt":   "",
	} {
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

// gwasZip holds one association at rs334, where the test genome carries the
// risk allele A.
func gwasZip(t *testing.T) []byte {
	t.Helper()
	cols := strings.Split("PUBMEDID,FIRST AUTHOR,DATE,JOURNAL,STUDY,DISEASE/TRAIT,MAPPED_GENE,REPORTED GENE(S),STRONGEST SNP-RISK ALLELE,"+
		"SNPS,RISK ALLELE FREQUENCY,P-VALUE,PVALUE_MLOG,OR or BETA,95% CI (TEXT),MAPPED_TRAIT,STUDY ACCESSION", ",")
	vals := strings.Split("1,Doe J,2017-10-23,Nature,A study,Malaria,HBB,HBB,rs334-A,rs334,0.05,1E-20,20,2.1,[1.5-2.7],malaria,GCST1", ",")
	var b bytes.Buffer
	zw := zip.NewWriter(&b)
	w, err := zw.CreateHeader(&zip.FileHeader{Name: "associations.tsv", Modified: time.Date(2026, 11, 18, 0, 0, 0, 0, time.UTC)})
	if err != nil {
		t.Fatal(err)
	}
	_, _ = w.Write([]byte(strings.Join(cols, "\t") + "\n" + strings.Join(vals, "\t") + "\n"))
	if err := zw.Close(); err != nil {
		t.Fatal(err)
	}
	return b.Bytes()
}

const (
	efoTSV = "Disease trait\tEFO term\tEFO URI\tParent term\tParent URI\n" +
		"Malaria\tmalaria\thttp://x/1\tInfectious disease\thttp://x/2\n"
	mgrel = "#CUI1|AUI1|STYPE1|REL|CUI2|AUI2|REAL|RUI|SAB|SL|SUPPRESS|\n" +
		"C0002895|A1|AUI|RO|C0441748|A2|inheritance_type_of|R1|OMIM|OMIM|N|\n"
	clingenCSV = `"CLINGEN GENE DISEASE VALIDITY CURATIONS","","","","","","","","",""` + "\n" +
		`"FILE CREATED: 2026-12-06","","","","","","","","",""` + "\n" +
		`"GENE SYMBOL","GENE ID (HGNC)","DISEASE LABEL","DISEASE ID (MONDO)","MOI","SOP","CLASSIFICATION","ONLINE REPORT","CLASSIFICATION DATE","GCEP"` + "\n" +
		`"HBB","HGNC:4827","sickle cell disease","MONDO:0011382","AR","SOP10","Definitive","https://example/hbb","2024-03-14T16:00:00.000Z","Hemoglobinopathy"` + "\n"
)

type fakeServer struct {
	vcf, zip, gwas []byte
	md5            string
}

func (f *fakeServer) ServeHTTP(w http.ResponseWriter, r *http.Request) {
	switch r.URL.Path {
	case "/clinvar.vcf.gz":
		_, _ = w.Write(f.vcf)
	case "/clinvar.vcf.gz.md5":
		_, _ = w.Write([]byte(f.md5 + "  /some/path/clinvar_20261129.vcf.gz\n"))
	case "/clinicalAnnotations.zip":
		_, _ = w.Write(f.zip)
	case "/gwas.zip":
		_, _ = w.Write(f.gwas)
	case "/efo.tsv":
		_, _ = w.Write([]byte(efoTSV))
	case "/mgrel.gz":
		_, _ = w.Write(gzBytes([]byte(mgrel)))
	case "/clingen.csv":
		_, _ = w.Write([]byte(clingenCSV))
	default:
		http.NotFound(w, r)
	}
}

func setup(t *testing.T) (*Updater, *fakeServer, *store.Store) {
	t.Helper()
	dir := t.TempDir()
	st, err := store.Open(dir)
	if err != nil {
		t.Fatal(err)
	}
	st.CheckInterval = 0
	t.Cleanup(func() { _ = st.Close() })
	g, _, err := genome.Parse(strings.NewReader("rs334\t11\t5248232\tAT\nrs4244285\t10\t96541616\tAG\n"))
	if err != nil {
		t.Fatal(err)
	}
	if err := st.DB.SaveGenome(context.Background(), g); err != nil {
		t.Fatal(err)
	}
	body := gz(t, vcf)
	sum := md5.Sum(body)
	fake := &fakeServer{vcf: body, zip: pgxZip(t), gwas: gwasZip(t), md5: hex.EncodeToString(sum[:])}
	srv := httptest.NewServer(fake)
	t.Cleanup(srv.Close)
	u := New(st.DB, "snpdex-test", dir)
	u.URLs = map[string]string{
		catalog.ClinVar: srv.URL + "/clinvar.vcf.gz",
		catalog.ClinPGx: srv.URL + "/clinicalAnnotations.zip",
		catalog.GWAS:    srv.URL + "/gwas.zip",
		catalog.EFO:     srv.URL + "/efo.tsv",
		catalog.MedGen:  srv.URL + "/mgrel.gz",
		catalog.ClinGen: srv.URL + "/clingen.csv",
	}
	return u, fake, st
}

func TestUpdateDownloadsSelectedSources(t *testing.T) {
	u, _, st := setup(t)
	var last Progress
	// Nothing was selected, so the defaults are downloaded.
	if err := u.Run(context.Background(), Options{}, func(p Progress) { last = p }); err != nil {
		t.Fatal(err)
	}
	var got []string
	for _, d := range last.Done {
		got = append(got, d.Source)
	}
	if want := catalog.Defaults(); strings.Join(got, ",") != strings.Join(want, ",") {
		t.Errorf("downloaded %v, want the defaults %v", got, want)
	}
	if last.State != "done" || len(last.Done) != 5 || last.Done[0].Version != "2026-11-29" || last.Done[0].Records != 1 ||
		last.Done[1].Version != "2025-07-05" || last.Done[1].Records != 1 ||
		last.Done[2].Source != store.SourceGWAS || last.Done[2].Version != "2026-11-18" || last.Done[2].Records != 1 {
		t.Errorf("progress = %+v", last)
	}
	snap := st.Snapshot(context.Background())
	if len(snap.Findings) != 3 || snap.Stats.GWAS != 1 {
		t.Errorf("findings = %+v", snap.Findings)
	}
	for _, f := range snap.Findings {
		switch f.Source {
		case store.SourceClinVar:
			if strings.Join(f.Inheritance, ",") != "Autosomal recessive" || f.Implication != "carrier" || len(f.Validity) != 0 {
				t.Errorf("clinvar finding = inheritance %v, implication %q, validity %v", f.Inheritance, f.Implication, f.Validity)
			}
		case store.SourceGWAS:
			if strings.Join(f.TraitCategories, ",") != "Infectious disease" {
				t.Errorf("gwas categories = %v", f.TraitCategories)
			}
		}
	}
	for _, s := range snap.Sources {
		if s.Name == store.SourceClinVar && (s.Version != "2026-11-29" || !strings.HasSuffix(s.URL, "/clinvar.vcf.gz")) {
			t.Errorf("clinvar source = %+v", s)
		}
	}
	// Downloads are removed after import.
	left, _ := filepath.Glob(filepath.Join(u.TempDir, ".download-*"))
	if len(left) != 0 {
		t.Errorf("temporary files left: %v", left)
	}
}

// ClinGen is not selected by default. Once it is downloaded, its verdict
// appears on the finding.
func TestOptionalCatalogue(t *testing.T) {
	u, _, st := setup(t)
	ctx := context.Background()
	if err := u.Run(ctx, Options{}, nil); err != nil {
		t.Fatal(err)
	}
	var last Progress
	if err := u.Run(ctx, Options{Sources: []string{catalog.ClinGen}}, func(p Progress) { last = p }); err != nil {
		t.Fatal(err)
	}
	if len(last.Done) != 1 || last.Done[0].Version != "2026-12-06" || last.Done[0].Records != 1 {
		t.Errorf("done = %+v", last.Done)
	}
	for _, f := range st.Snapshot(ctx).Findings {
		if f.Source == store.SourceClinVar && (len(f.Validity) != 1 || f.Validity[0].Classification != "Definitive") {
			t.Errorf("validity = %+v", f.Validity)
		}
	}
}

// The saved selection decides what runs when no sources are named.
func TestSavedSelection(t *testing.T) {
	u, _, _ := setup(t)
	ctx := context.Background()
	if err := u.DB.SaveSelectedCatalogs(ctx, []string{catalog.ClinPGx}); err != nil {
		t.Fatal(err)
	}
	var last Progress
	if err := u.Run(ctx, Options{}, func(p Progress) { last = p }); err != nil {
		t.Fatal(err)
	}
	if len(last.Done) != 1 || last.Done[0].Source != catalog.ClinPGx {
		t.Errorf("done = %+v", last.Done)
	}
}

func TestChecksumMismatchKeepsOldData(t *testing.T) {
	u, fake, st := setup(t)
	if err := u.Run(context.Background(), Options{Sources: []string{store.SourceClinVar}}, nil); err != nil {
		t.Fatal(err)
	}
	fake.md5 = strings.Repeat("0", 32)
	var last Progress
	err := u.Run(context.Background(), Options{Sources: []string{store.SourceClinVar}}, func(p Progress) { last = p })
	if err == nil || !strings.Contains(err.Error(), "checksum mismatch") || last.State != "failed" {
		t.Fatalf("err=%v state=%s", err, last.State)
	}
	if n := len(st.Snapshot(context.Background()).Findings); n != 1 {
		t.Errorf("findings after a failed update = %d", n)
	}
}

func TestLocalFiles(t *testing.T) {
	u, _, st := setup(t)
	for _, id := range catalog.IDs() {
		u.URLs[id] = "http://127.0.0.1:1/unused"
	}
	dir := t.TempDir()
	vcfPath := filepath.Join(dir, "clinvar.vcf") // plain text works too
	zipPath := filepath.Join(dir, "clinicalAnnotations.zip")
	if err := os.WriteFile(vcfPath, []byte(vcf), 0o600); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(zipPath, pgxZip(t), 0o600); err != nil {
		t.Fatal(err)
	}
	gwasPath := filepath.Join(dir, "gwas.zip")
	if err := os.WriteFile(gwasPath, gwasZip(t), 0o600); err != nil {
		t.Fatal(err)
	}
	files := map[string]string{catalog.ClinVar: vcfPath, catalog.ClinPGx: zipPath, catalog.GWAS: gwasPath}
	if err := u.Run(context.Background(), Options{Sources: []string{catalog.ClinVar, catalog.ClinPGx, catalog.GWAS}, Files: files}, nil); err != nil {
		t.Fatal(err)
	}
	if n := len(st.Snapshot(context.Background()).Findings); n != 3 {
		t.Errorf("findings = %d", n)
	}
}

func TestRejectsGRCh38(t *testing.T) {
	u, _, _ := setup(t)
	p := filepath.Join(t.TempDir(), "x.vcf")
	if err := os.WriteFile(p, []byte(strings.Replace(vcf, "GRCh37", "GRCh38", 1)), 0o600); err != nil {
		t.Fatal(err)
	}
	err := u.Run(context.Background(), Options{Sources: []string{store.SourceClinVar}, Files: map[string]string{catalog.ClinVar: p}}, nil)
	if err == nil || !strings.Contains(err.Error(), "GRCh37") {
		t.Errorf("err = %v", err)
	}
}

func TestCancel(t *testing.T) {
	u, _, _ := setup(t)
	ctx, cancel := context.WithCancel(context.Background())
	cancel()
	var last Progress
	err := u.Run(ctx, Options{}, func(p Progress) { last = p })
	if !errors.Is(err, context.Canceled) || last.State != "cancelled" {
		t.Errorf("err=%v state=%s", err, last.State)
	}
}

func TestUnknownSource(t *testing.T) {
	u, _, _ := setup(t)
	if err := u.Run(context.Background(), Options{Sources: []string{"snpedia"}}, nil); err == nil {
		t.Error("want an error for an unknown source")
	}
}

// A download that grows past its limit stops instead of filling the disk,
// whether or not the server sends a Content-Length.
func TestDownloadLimit(t *testing.T) {
	big := bytes.Repeat([]byte("x"), 4096)
	for name, handler := range map[string]http.HandlerFunc{
		"with length": func(w http.ResponseWriter, r *http.Request) { _, _ = w.Write(big) },
		"streamed": func(w http.ResponseWriter, r *http.Request) {
			for i := 0; i < 4; i++ {
				_, _ = w.Write(big[:1024])
				w.(http.Flusher).Flush()
			}
		},
	} {
		srv := httptest.NewServer(handler)
		u, _, _ := setup(t)
		_, _, err := u.download(context.Background(), "test", srv.URL, 1000)
		srv.Close()
		if !errors.Is(err, errTooLarge) {
			t.Errorf("%s: err = %v", name, err)
		}
		left, _ := filepath.Glob(filepath.Join(u.TempDir, ".download-*"))
		if len(left) != 0 {
			t.Errorf("%s: temporary files left: %v", name, left)
		}
	}
}
