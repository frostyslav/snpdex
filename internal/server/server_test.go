package server

import (
	"bytes"
	"context"
	"encoding/json"
	"io"
	"log/slog"
	"mime/multipart"
	"net/http"
	"net/http/httptest"
	"strings"
	"testing"
	"time"

	"github.com/frostyslav/snpdex/internal/catalog"
	"github.com/frostyslav/snpdex/internal/clinpgx"
	"github.com/frostyslav/snpdex/internal/clinvar"
	"github.com/frostyslav/snpdex/internal/genome"
	"github.com/frostyslav/snpdex/internal/gwas"
	"github.com/frostyslav/snpdex/internal/snpedia"
	"github.com/frostyslav/snpdex/internal/store"
)

func testNow() time.Time { return time.Unix(1_700_000_000, 0) }

func seed(t *testing.T, st *store.Store) {
	t.Helper()
	ctx := context.Background()
	g, _, err := genome.Parse(strings.NewReader("rs334\t11\t5248232\tAT\nrs429358\t19\t45411941\tCC\nrs4244285\t10\t96541616\tAG\nrs9\t1\t1\t--\n"))
	if err != nil {
		t.Fatal(err)
	}
	if err := st.DB.SaveGenome(ctx, g); err != nil {
		t.Fatal(err)
	}
	recs := []clinvar.Record{
		{VariationID: 15333, RSID: "rs334", Chrom: "11", Pos: 5248232, Ref: "T", Alt: "A", Genes: []string{"HBB"},
			Significance: "Pathogenic", Class: clinvar.Pathogenic, ReviewStatus: "reviewed by expert panel", Stars: 3,
			Conditions: []string{"Sickle cell anemia"}, MaxAF: 0.01, HasAF: true},
		{VariationID: 17864, RSID: "rs429358", Chrom: "19", Pos: 45411941, Ref: "T", Alt: "C", Genes: []string{"APOE"},
			Significance: "risk factor", Class: clinvar.Risk, Stars: 0, Conditions: []string{"Alzheimer disease"}, MaxAF: 0.15, HasAF: true},
	}
	_, err = st.DB.ReplaceClinVar(ctx, store.SourceInfo{URL: "u", UpdatedAt: time.Now()}, func(add func(*clinvar.Record) error) (string, error) {
		for i := range recs {
			if err := add(&recs[i]); err != nil {
				return "", err
			}
		}
		return "2026-11-29", nil
	})
	if err != nil {
		t.Fatal(err)
	}
	_, err = st.DB.ReplaceClinPGx(ctx, store.SourceInfo{Version: "2025-07-05", URL: "u", UpdatedAt: time.Now()}, []clinpgx.Annotation{{
		ID: "1449", RSID: "rs4244285", Gene: "CYP2C19", Level: "1A", Categories: []string{"Efficacy"}, Drugs: []string{"clopidogrel"},
		URL:       "https://www.clinpgx.org/clinicalAnnotation/1449",
		Genotypes: []clinpgx.Genotype{{Genotype: "AG", Text: "intermediate metabolizer"}, {Genotype: "GG", Text: "normal"}},
	}})
	if err != nil {
		t.Fatal(err)
	}
}

func newTestServer(t *testing.T, ollamaURL string) (*Server, *httptest.Server) {
	t.Helper()
	dir := t.TempDir()
	st, err := store.Open(dir)
	if err != nil {
		t.Fatal(err)
	}
	st.CheckInterval = 0
	t.Cleanup(func() { _ = st.Close() })
	seed(t, st)
	if ollamaURL == "" {
		ollamaURL = "http://127.0.0.1:1"
	}
	s := New(context.Background(), Config{Version: "test", DataDir: dir, OllamaURL: ollamaURL, Metrics: true}, st,
		slog.New(slog.NewTextHandler(io.Discard, nil)))
	ts := httptest.NewServer(s.Handler())
	t.Cleanup(ts.Close)
	return s, ts
}

func getJSON(t *testing.T, url string, v any) int {
	t.Helper()
	res, err := http.Get(url)
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = res.Body.Close() }()
	if v != nil {
		if err := json.NewDecoder(res.Body).Decode(v); err != nil {
			t.Fatal(err)
		}
	}
	return res.StatusCode
}

type findingsPage struct {
	Total, Filtered, Pages int
	Findings               []struct {
		ID, RSID, Source, Label, Zygosity string
	}
}

func TestFindingsFilteringPagingAndSorting(t *testing.T) {
	_, ts := newTestServer(t, "")
	var out findingsPage
	if code := getJSON(t, ts.URL+"/api/findings", &out); code != 200 || out.Total != 3 || out.Findings[0].ID != "clinvar:15333" {
		t.Fatalf("code=%d out=%+v", code, out)
	}
	getJSON(t, ts.URL+"/api/findings?source=clinpgx", &out)
	if out.Filtered != 1 || out.Findings[0].Label != "Level 1A" {
		t.Errorf("source filter: %+v", out)
	}
	getJSON(t, ts.URL+"/api/findings?class=risk&source=clinvar", &out)
	if out.Filtered != 1 || out.Findings[0].RSID != "rs429358" || out.Findings[0].Zygosity != "homozygous" {
		t.Errorf("class filter: %+v", out)
	}
	getJSON(t, ts.URL+"/api/findings?min_stars=2", &out)
	if out.Filtered != 1 || out.Findings[0].RSID != "rs334" {
		t.Errorf("min stars limits to ClinVar findings with 2 or more stars: %+v", out)
	}
	getJSON(t, ts.URL+"/api/findings?q=clopidogrel", &out)
	if out.Filtered != 1 {
		t.Errorf("search: %+v", out)
	}
	getJSON(t, ts.URL+"/api/findings?page_size=1&page=2&sort=rsid&order=asc", &out)
	if out.Pages != 3 || len(out.Findings) != 1 || out.Findings[0].RSID != "rs4244285" {
		t.Errorf("paging: %+v", out)
	}
	for _, bad := range []string{"sort=x", "order=up", "page=-1", "page_size=0", "min_stars=9", "source=nope", "zygosity=x"} {
		if code := getJSON(t, ts.URL+"/api/findings?"+bad, nil); code != 400 {
			t.Errorf("%s: code %d, want 400", bad, code)
		}
	}
}

func TestGWASFindings(t *testing.T) {
	s, ts := newTestServer(t, "")
	assoc := gwas.Association{RSID: "rs429358", Gene: "APOE", Trait: "Alzheimer disease", Allele: "C", PValue: "1E-100", MLogP: 100,
		Author: "Doe J", Journal: "Nature", Date: "2017-10-23", Accession: "GCST1"}
	_, err := s.store.DB.ReplaceGWAS(context.Background(), store.SourceInfo{URL: "u", UpdatedAt: time.Now()},
		func(add func(*gwas.Association) error) (string, error) { return "2026-11-18", add(&assoc) })
	if err != nil {
		t.Fatal(err)
	}
	s.store.Invalidate()
	var out findingsPage
	if code := getJSON(t, ts.URL+"/api/findings?source=gwas", &out); code != 200 || out.Total != 4 || out.Filtered != 1 {
		t.Fatalf("code=%d out=%+v", code, out)
	}
	f := out.Findings[0]
	if f.Label != "Association" || f.Zygosity != "homozygous" || !strings.HasPrefix(f.ID, "gwas:") {
		t.Errorf("finding = %+v", f)
	}
	if code := getJSON(t, ts.URL+"/api/findings/"+f.ID, nil); code != 200 {
		t.Errorf("detail code = %d", code)
	}
	var all findingsPage
	getJSON(t, ts.URL+"/api/findings", &all)
	if all.Findings[len(all.Findings)-1].ID != f.ID {
		t.Errorf("GWAS findings should rank last: %+v", all.Findings)
	}
}

func TestSNPediaFindings(t *testing.T) {
	s, ts := newTestServer(t, "")
	gs := []snpedia.Genotype{{RSID: "rs334", A1: "A", A2: "T", Magnitude: 3, Repute: "Bad", Summary: "sickle cell trait", Gene: "HBB", Orientation: "plus"}}
	if _, err := s.store.DB.ReplaceSNPedia(context.Background(), store.SourceInfo{Version: "2026-05-20", URL: "u", UpdatedAt: time.Now()}, gs); err != nil {
		t.Fatal(err)
	}
	s.store.Invalidate()
	var out struct {
		Total, Filtered int
		Findings        []struct {
			ID, Source, Label, Repute, Strand string
			StrandBasis                       string `json:"strand_basis"`
			Magnitude, Importance             float64
		}
	}
	if code := getJSON(t, ts.URL+"/api/findings?source=snpedia", &out); code != 200 || out.Total != 4 || out.Filtered != 1 {
		t.Fatalf("code=%d out=%+v", code, out)
	}
	f := out.Findings[0]
	if f.ID != "snpedia:rs334-AT" || f.Label != "Magnitude 3" || f.Repute != "Bad" || f.Magnitude != 3 || f.Strand != "as reported" || f.StrandBasis != "orientation" {
		t.Errorf("finding = %+v", f)
	}
	if code := getJSON(t, ts.URL+"/api/findings/"+f.ID, nil); code != 200 {
		t.Errorf("detail code = %d", code)
	}
	var st struct{ Stats struct{ SNPedia int } }
	getJSON(t, ts.URL+"/api/status", &st)
	if st.Stats.SNPedia != 1 {
		t.Errorf("stats = %+v", st)
	}
	res, err := http.Get(ts.URL + "/api/export?format=csv&source=snpedia")
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = res.Body.Close() }()
	body, _ := io.ReadAll(res.Body)
	if res.StatusCode != http.StatusOK || !strings.Contains(string(body), "SNPedia") || !strings.Contains(string(body), "sickle cell trait") {
		t.Errorf("export: %d %s", res.StatusCode, body)
	}
}
func TestFindingDetail(t *testing.T) {
	_, ts := newTestServer(t, "")
	var f struct {
		Summary string
		Others  []struct{ Genotype string }
	}
	if code := getJSON(t, ts.URL+"/api/findings/clinpgx:1449", &f); code != 200 || f.Summary != "intermediate metabolizer" || len(f.Others) != 1 {
		t.Fatalf("code=%d f=%+v", code, f)
	}
	if code := getJSON(t, ts.URL+"/api/findings/clinvar:1", nil); code != 404 {
		t.Errorf("unknown finding: %d", code)
	}
}

func TestStatusAndFacets(t *testing.T) {
	_, ts := newTestServer(t, "")
	var st struct {
		Genome  struct{ SNPs int }
		Sources []struct{ Name, Version string }
		Stats   struct {
			Findings  int `json:"findings"`
			Attention int `json:"attention"`
			NoCalls   int `json:"no_calls"`
		}
		Update struct{ State string }
	}
	getJSON(t, ts.URL+"/api/status", &st)
	if st.Genome.SNPs != 4 || len(st.Sources) != 2 || st.Stats.Findings != 3 || st.Stats.Attention != 1 || st.Stats.NoCalls != 1 || st.Update.State != "idle" {
		t.Errorf("status = %+v", st)
	}
	var facets struct {
		Classes []struct {
			Name  string
			Count int
		}
		Chromosomes []string
	}
	getJSON(t, ts.URL+"/api/facets", &facets)
	if facets.Classes[0].Name != "pathogenic" || facets.Classes[0].Count != 1 || strings.Join(facets.Chromosomes, ",") != "10,11,19" {
		t.Errorf("facets = %+v", facets)
	}
}

func TestExportFormats(t *testing.T) {
	_, ts := newTestServer(t, "")
	for format, want := range map[string]string{"csv": "text/csv", "xlsx": "spreadsheetml", "json": "application/json"} {
		res, err := http.Get(ts.URL + "/api/export?format=" + format)
		if err != nil {
			t.Fatal(err)
		}
		_ = res.Body.Close()
		if res.StatusCode != http.StatusOK || !strings.Contains(res.Header.Get("Content-Type"), want) || !strings.Contains(res.Header.Get("Content-Disposition"), "."+format) {
			t.Errorf("%s: %d %v", format, res.StatusCode, res.Header)
		}
	}
	if code := getJSON(t, ts.URL+"/api/export?format=pdf", nil); code != 400 {
		t.Errorf("pdf: %d", code)
	}
}

func upload(t *testing.T, url, field, name, body string) (int, map[string]any) {
	t.Helper()
	var buf bytes.Buffer
	mw := multipart.NewWriter(&buf)
	fw, err := mw.CreateFormFile(field, name)
	if err != nil {
		t.Fatal(err)
	}
	if _, err := fw.Write([]byte(body)); err != nil {
		t.Fatal(err)
	}
	if err := mw.Close(); err != nil {
		t.Fatal(err)
	}
	res, err := http.Post(url+"/api/import", mw.FormDataContentType(), &buf)
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = res.Body.Close() }()
	var out map[string]any
	if err := json.NewDecoder(res.Body).Decode(&out); err != nil {
		t.Fatal(err)
	}
	return res.StatusCode, out
}

func TestImportReplacesGenome(t *testing.T) {
	_, ts := newTestServer(t, "")
	code, out := upload(t, ts.URL, "file", "mine.txt", "rs334\t11\t5248232\tAA\nrs4244285\t10\t96541616\tGG\n")
	if code != http.StatusOK || out["report"].(map[string]any)["imported"].(float64) != 2 {
		t.Fatalf("import: %d %v", code, out)
	}
	var st struct {
		Genome struct{ Source string }
		Stats  struct{ Findings int }
	}
	getJSON(t, ts.URL+"/api/status", &st)
	// AA at rs334 is homozygous for the pathogenic allele; GG at rs4244285 has its own statement.
	if st.Genome.Source != "mine.txt" || st.Stats.Findings != 2 {
		t.Errorf("status = %+v", st)
	}
	var health struct{ Status string }
	if code := getJSON(t, ts.URL+"/api/health", &health); code != 200 || health.Status != "healthy" {
		t.Errorf("health after import: %d %+v", code, health)
	}
	if code, out := upload(t, ts.URL, "file", "bad.txt", "nonsense\n"); code != http.StatusUnprocessableEntity || out["error"] == nil {
		t.Errorf("bad file: %d %v", code, out)
	}
	if code, _ := upload(t, ts.URL, "wrong", "x.txt", "rs1\t1\t1\tAA\n"); code != http.StatusBadRequest {
		t.Errorf("missing field: %d", code)
	}
}

func TestImportRejectsOversizedUpload(t *testing.T) {
	s, _ := newTestServer(t, "")
	s.cfg.MaxUpload = 1024
	ts := httptest.NewServer(s.Handler())
	defer ts.Close()
	code, _ := upload(t, ts.URL, "file", "big.txt", strings.Repeat("rs1\t1\t100\tAG\n", 500))
	if code != http.StatusRequestEntityTooLarge {
		t.Errorf("status = %d, want 413", code)
	}
}

func TestUpdateEndpoint(t *testing.T) {
	s, ts := newTestServer(t, "")
	// Point the updater at a server that fails, so no real download happens.
	bad := httptest.NewServer(http.NotFoundHandler())
	defer bad.Close()
	s.cfg.URLs = map[string]string{"clinvar": bad.URL + "/clinvar.vcf.gz", "clinpgx": bad.URL + "/x.zip"}

	post := func(body string) int {
		res, err := http.Post(ts.URL+"/api/update", "application/json", strings.NewReader(body))
		if err != nil {
			t.Fatal(err)
		}
		_ = res.Body.Close()
		return res.StatusCode
	}
	if c := post(`{"sources":["nope"]}`); c != http.StatusBadRequest {
		t.Errorf("unknown source: %d", c)
	}
	if c := post(`{"sources":["clinpgx"]}`); c != http.StatusAccepted {
		t.Fatalf("start: %d", c)
	}
	var p struct{ State, Message string }
	for i := 0; i < 50; i++ {
		getJSON(t, ts.URL+"/api/update", &p)
		if p.State == "failed" {
			break
		}
		time.Sleep(20 * time.Millisecond)
	}
	if p.State != "failed" || !strings.Contains(p.Message, "404") {
		t.Errorf("update progress = %+v", p)
	}
	// The failed update left the data alone.
	var out findingsPage
	if getJSON(t, ts.URL+"/api/findings", &out); out.Total != 3 {
		t.Errorf("findings after failed update = %d", out.Total)
	}
}

func TestHostAndOriginChecks(t *testing.T) {
	_, ts := newTestServer(t, "")
	do := func(method, host, origin string) int {
		req, err := http.NewRequest(method, ts.URL+"/api/update", nil)
		if err != nil {
			t.Fatal(err)
		}
		if host != "" {
			req.Host = host
		}
		if origin != "" {
			req.Header.Set("Origin", origin)
		}
		res, err := http.DefaultClient.Do(req)
		if err != nil {
			t.Fatal(err)
		}
		_ = res.Body.Close()
		return res.StatusCode
	}
	if c := do("GET", "evil.example", ""); c != 403 {
		t.Errorf("foreign host: %d", c)
	}
	if c := do("GET", "localhost:8080", ""); c != 200 {
		t.Errorf("localhost: %d", c)
	}
	if c := do("DELETE", "", "http://evil.example"); c != 403 {
		t.Errorf("cross-origin delete: %d", c)
	}
	if c := do("DELETE", "", ts.URL); c != 202 {
		t.Errorf("same-origin delete: %d", c)
	}
}

func TestSecurityHeadersAndMetrics(t *testing.T) {
	_, ts := newTestServer(t, "")
	getJSON(t, ts.URL+"/api/health", nil)
	res, err := http.Get(ts.URL + "/")
	if err != nil {
		t.Fatal(err)
	}
	_ = res.Body.Close()
	if !strings.Contains(res.Header.Get("Content-Security-Policy"), "default-src 'self'") || res.Header.Get("X-Frame-Options") != "DENY" {
		t.Errorf("headers = %v", res.Header)
	}
	res, err = http.Get(ts.URL + "/api/health")
	if err != nil {
		t.Fatal(err)
	}
	_ = res.Body.Close()
	if res.Header.Get("Cache-Control") != "no-store" {
		t.Error("API responses must not be cached")
	}
	res, err = http.Get(ts.URL + "/metrics")
	if err != nil {
		t.Fatal(err)
	}
	body, _ := io.ReadAll(res.Body)
	_ = res.Body.Close()
	for _, want := range []string{`snpdex_http_requests_total{method="GET",route="GET /api/health",status="200"}`, "snpdex_genome_snps 4", "snpdex_findings 3"} {
		if !strings.Contains(string(body), want) {
			t.Errorf("metrics missing %q", want)
		}
	}
}

func TestStaticAssets(t *testing.T) {
	_, ts := newTestServer(t, "")
	for _, p := range []string{"/", "/static/app.js", "/static/style.css", "/static/favicon.svg"} {
		res, err := http.Get(ts.URL + p)
		if err != nil {
			t.Fatal(err)
		}
		_ = res.Body.Close()
		if res.StatusCode != http.StatusOK {
			t.Errorf("%s: %d", p, res.StatusCode)
		}
	}
}

func TestRateLimiter(t *testing.T) {
	l := newLimiter(1, 3)
	now := testNow()
	for i := 0; i < 3; i++ {
		if !l.allow("a", now) {
			t.Fatalf("request %d denied within burst", i)
		}
	}
	if l.allow("a", now) {
		t.Error("burst exceeded but allowed")
	}
	if !l.allow("b", now) {
		t.Error("other clients are limited separately")
	}
	if !l.allow("a", now.Add(1100*time.Millisecond)) {
		t.Error("token should refill")
	}
}

func putJSON(t *testing.T, url, body string, v any) int {
	t.Helper()
	req, err := http.NewRequest(http.MethodPut, url, strings.NewReader(body))
	if err != nil {
		t.Fatal(err)
	}
	req.Header.Set("Content-Type", "application/json")
	res, err := http.DefaultClient.Do(req)
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = res.Body.Close() }()
	if v != nil {
		_ = json.NewDecoder(res.Body).Decode(v)
	}
	return res.StatusCode
}

type catalogList struct {
	Catalogs []struct {
		ID         string
		Selected   bool
		Downloaded *struct{ Records int }
	}
	Error string
}

func (l catalogList) selected() string {
	var ids []string
	for _, c := range l.Catalogs {
		if c.Selected {
			ids = append(ids, c.ID)
		}
	}
	return strings.Join(ids, ",")
}

func TestCatalogSelection(t *testing.T) {
	_, ts := newTestServer(t, "")
	var out catalogList
	if getJSON(t, ts.URL+"/api/catalogs", &out); out.selected() != "clinvar,clinpgx,gwas,efo,medgen" {
		t.Errorf("default selection = %s", out.selected())
	}
	for _, c := range out.Catalogs {
		// The test data has ClinVar and ClinPGx and nothing else.
		if want := c.ID == "clinvar" || c.ID == "clinpgx"; want != (c.Downloaded != nil) {
			t.Errorf("%s: downloaded = %+v", c.ID, c.Downloaded)
		}
	}
	if code := putJSON(t, ts.URL+"/api/catalogs", `{"selected":["clinvar","clingen"]}`, &out); code != 200 || out.selected() != "clinvar,clingen" {
		t.Fatalf("save: %d %s", code, out.selected())
	}
	var status struct {
		Catalogs []struct {
			ID       string
			Selected bool
		}
	}
	getJSON(t, ts.URL+"/api/status", &status)
	if len(status.Catalogs) != len(catalog.All) || !status.Catalogs[5].Selected || status.Catalogs[1].Selected {
		t.Errorf("status catalogs = %+v", status.Catalogs)
	}
	// An add-on needs the catalogue it adds detail to, selected or downloaded.
	for name, body := range map[string]string{
		"unknown":         `{"selected":["nope"]}`,
		"missing partner": `{"selected":["efo"]}`,
		"bad json":        `{`,
	} {
		if code := putJSON(t, ts.URL+"/api/catalogs", body, nil); code == 200 {
			t.Errorf("%s: want an error", name)
		}
	}
	if code := putJSON(t, ts.URL+"/api/catalogs", `{"selected":[]}`, &out); code != 200 || out.selected() != "" {
		t.Errorf("select none: %d %q", code, out.selected())
	}
	// Starting an update with nothing selected is refused, not a no-op.
	res, err := http.Post(ts.URL+"/api/update", "application/json", strings.NewReader(`{}`))
	if err != nil {
		t.Fatal(err)
	}
	_ = res.Body.Close()
	if res.StatusCode != http.StatusBadRequest {
		t.Errorf("update with nothing selected: %d", res.StatusCode)
	}
}
