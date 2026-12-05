package server

import (
	"bufio"
	"net/http"
	"net/http/httptest"
	"strings"
	"testing"
)

func fakeOllama() *httptest.Server {
	return httptest.NewServer(http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		switch r.URL.Path {
		case "/api/tags":
			_, _ = w.Write([]byte(`{"models":[{"name":"m1"}]}`))
		case "/api/generate":
			_, _ = w.Write([]byte(`{"response":"Hello","done":false}` + "\n" + `{"response":"","done":true}` + "\n"))
		case "/api/chat":
			_, _ = w.Write([]byte(`{"message":{"content":"Hi"},"done":true}` + "\n"))
		}
	}))
}

func readEvents(t *testing.T, res *http.Response) string {
	t.Helper()
	var b strings.Builder
	sc := bufio.NewScanner(res.Body)
	for sc.Scan() {
		b.WriteString(sc.Text())
	}
	return b.String()
}

func TestOllamaEndpoints(t *testing.T) {
	fo := fakeOllama()
	defer fo.Close()
	_, ts := newTestServer(t, fo.URL)

	var st struct {
		Available bool
		Models    []string
	}
	getJSON(t, ts.URL+"/api/ollama/status", &st)
	if !st.Available || len(st.Models) != 1 {
		t.Fatalf("status = %+v", st)
	}

	post := func(path, body string) *http.Response {
		res, err := http.Post(ts.URL+path, "application/json", strings.NewReader(body))
		if err != nil {
			t.Fatal(err)
		}
		return res
	}
	res := post("/api/ollama/explain", `{"id":"clinvar:15333","model":"m1"}`)
	defer func() { _ = res.Body.Close() }()
	if out := readEvents(t, res); !strings.Contains(out, `"token":"Hello"`) || !strings.Contains(out, `"done":true`) {
		t.Errorf("explain stream = %q", out)
	}
	chat := post("/api/ollama/chat", `{"model":"m1","messages":[{"role":"user","content":"hi"}]}`)
	defer func() { _ = chat.Body.Close() }()
	if out := readEvents(t, chat); !strings.Contains(out, `"token":"Hi"`) {
		t.Errorf("chat stream = %q", out)
	}

	for name, c := range map[string]struct{ path, body string }{
		"bad model":    {"/api/ollama/explain", `{"id":"clinvar:15333","model":"a b"}`},
		"unknown snp":  {"/api/ollama/explain", `{"id":"clinvar:404","model":"m1"}`},
		"system role":  {"/api/ollama/chat", `{"model":"m1","messages":[{"role":"system","content":"x"}]}`},
		"no messages":  {"/api/ollama/chat", `{"model":"m1","messages":[]}`},
		"long message": {"/api/ollama/chat", `{"model":"m1","messages":[{"role":"user","content":"` + strings.Repeat("x", 4001) + `"}]}`},
		"bad json":     {"/api/ollama/chat", `{`},
	} {
		res := post(c.path, c.body)
		_ = res.Body.Close()
		if res.StatusCode < 400 || res.StatusCode >= 500 {
			t.Errorf("%s: status %d, want a 4xx", name, res.StatusCode)
		}
	}
}

func TestOllamaDownReportsUnavailable(t *testing.T) {
	_, ts := newTestServer(t, "")
	var st struct{ Available bool }
	if code := getJSON(t, ts.URL+"/api/ollama/status", &st); code != 200 || st.Available {
		t.Errorf("code=%d status=%+v", code, st)
	}
}
