package server

import (
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"mime/multipart"
	"net/http"
	"net/url"
	"os"
	"path/filepath"
	"slices"
	"strconv"
	"strings"
	"time"

	"github.com/frostyslav/snpdex/internal/analysis"
	"github.com/frostyslav/snpdex/internal/catalog"
	"github.com/frostyslav/snpdex/internal/export"
	"github.com/frostyslav/snpdex/internal/genome"
	"github.com/frostyslav/snpdex/internal/ollama"
	"github.com/frostyslav/snpdex/internal/store"
	"github.com/frostyslav/snpdex/internal/update"
)

func (s *Server) snapshot(r *http.Request) *store.Snapshot {
	snap := s.store.Snapshot(r.Context())
	if snap.Err != nil {
		s.log.Error("reading the database", "err", snap.Err)
	}
	return snap
}

func (s *Server) handleHealth(w http.ResponseWriter, r *http.Request) {
	snap := s.snapshot(r)
	status := "healthy"
	switch {
	case snap.Err != nil:
		writeJSON(w, http.StatusServiceUnavailable, map[string]any{"status": "unhealthy", "version": s.cfg.Version})
		return
	case snap.Genome == nil || len(snap.Sources) == 0:
		status = "degraded" // up, but nothing to show yet
	}
	writeJSON(w, http.StatusOK, map[string]any{
		"status":      status,
		"version":     s.cfg.Version,
		"genome_snps": snap.Genome.Len(),
		"findings":    len(snap.Findings),
	})
}

type genomeStatus struct {
	Loaded     bool   `json:"loaded"`
	SNPs       int    `json:"snps"`
	Format     string `json:"format,omitempty"`
	Build      string `json:"build,omitempty"`
	Source     string `json:"source,omitempty"`
	ImportedAt string `json:"imported_at,omitempty"`
}

func (s *Server) handleStatus(w http.ResponseWriter, r *http.Request) {
	snap := s.snapshot(r)
	gs := genomeStatus{Loaded: snap.Genome != nil}
	if snap.Genome != nil {
		m := snap.Genome.Meta
		gs.SNPs, gs.Format, gs.Build, gs.Source, gs.ImportedAt = snap.Genome.Len(), string(m.Format), m.Build, m.Source, m.ImportedAt
	}
	sources := snap.Sources
	if sources == nil {
		sources = []store.SourceInfo{}
	}
	writeJSON(w, http.StatusOK, map[string]any{
		"version":  s.cfg.Version,
		"genome":   gs,
		"sources":  sources,
		"catalogs": s.catalogStatus(r.Context(), snap),
		"stats":    snap.Stats,
		"update":   s.updates.status(),
		"ollama":   s.cfg.OllamaURL,
	})
}

func (s *Server) handleFacets(w http.ResponseWriter, r *http.Request) {
	snap := s.snapshot(r)
	writeJSON(w, http.StatusOK, map[string]any{
		"classes":     snap.Stats.Classes,
		"levels":      snap.Stats.Levels,
		"chromosomes": snap.Chromosomes,
		"categories":  snap.Stats.TraitCategories,
	})
}

// query is a parsed findings request.
type query struct {
	filter   analysis.Filter
	sort     string
	desc     bool
	page     int
	pageSize int
}

const maxPageSize = 500

func parseQuery(v url.Values) (query, error) {
	q := query{sort: "importance", desc: true, page: 1, pageSize: 50}
	f := &q.filter
	f.Query = v.Get("q")
	f.Chromosome = v.Get("chromosome")
	f.Category = v.Get("category")
	f.Classes = v["class"]
	f.Levels = v["level"]
	switch src := v.Get("source"); src {
	case "", analysis.SourceClinVar, analysis.SourceClinPGx, analysis.SourceGWAS, analysis.SourceSNPedia:
		f.Source = src
	default:
		return q, errors.New("source must be clinvar, clinpgx, gwas or snpedia")
	}
	switch z := v.Get("zygosity"); z {
	case "", "heterozygous", "homozygous":
		f.Zygosity = z
	default:
		return q, errors.New("zygosity must be heterozygous or homozygous")
	}
	switch strings.ToLower(v.Get("hide_rare")) {
	case "1", "true", "yes", "on":
		f.HideRare = true
	}
	var err error
	if s := v.Get("min_stars"); s != "" {
		if f.MinStars, err = strconv.Atoi(s); err != nil || f.MinStars < 0 || f.MinStars > 4 {
			return q, errors.New("min_stars must be between 0 and 4")
		}
	}
	if s := v.Get("sort"); s != "" {
		known := false
		for _, name := range analysis.SortFields {
			known = known || name == s
		}
		if !known {
			return q, fmt.Errorf("sort must be one of %s", strings.Join(analysis.SortFields, ", "))
		}
		q.sort, q.desc = s, s == "importance"
	}
	switch strings.ToLower(v.Get("order")) {
	case "asc":
		q.desc = false
	case "desc":
		q.desc = true
	case "":
	default:
		return q, errors.New("order must be asc or desc")
	}
	if s := v.Get("page"); s != "" {
		if q.page, err = strconv.Atoi(s); err != nil || q.page < 1 {
			return q, errors.New("page must be a positive integer")
		}
	}
	if s := v.Get("page_size"); s != "" {
		if q.pageSize, err = strconv.Atoi(s); err != nil || q.pageSize < 1 {
			return q, errors.New("page_size must be a positive integer")
		}
		q.pageSize = min(q.pageSize, maxPageSize)
	}
	return q, nil
}

func (q query) run(all []analysis.Finding) []analysis.Finding {
	out := q.filter.Apply(all)
	if q.sort != "importance" || !q.desc {
		analysis.Sort(out, q.sort, q.desc)
	}
	return out
}

func (s *Server) handleFindings(w http.ResponseWriter, r *http.Request) {
	q, err := parseQuery(r.URL.Query())
	if err != nil {
		apiError(w, http.StatusBadRequest, err.Error())
		return
	}
	snap := s.snapshot(r)
	fs := q.run(snap.Findings)
	pages := max(1, (len(fs)+q.pageSize-1)/q.pageSize)
	start := min((q.page-1)*q.pageSize, len(fs))
	end := min(start+q.pageSize, len(fs))
	page := fs[start:end]
	if page == nil {
		page = []analysis.Finding{}
	}
	writeJSON(w, http.StatusOK, map[string]any{
		"total":     len(snap.Findings),
		"filtered":  len(fs),
		"page":      q.page,
		"page_size": q.pageSize,
		"pages":     pages,
		"findings":  page,
	})
}

func (s *Server) handleFinding(w http.ResponseWriter, r *http.Request) {
	f, ok := s.snapshot(r).Finding(r.PathValue("id"))
	if !ok {
		apiError(w, http.StatusNotFound, "no finding "+r.PathValue("id"))
		return
	}
	writeJSON(w, http.StatusOK, f)
}

func (s *Server) handleExport(w http.ResponseWriter, r *http.Request) {
	q, err := parseQuery(r.URL.Query())
	if err != nil {
		apiError(w, http.StatusBadRequest, err.Error())
		return
	}
	fs := q.run(s.snapshot(r).Findings)
	format := strings.ToLower(r.URL.Query().Get("format"))
	if format == "" {
		format = "csv"
	}
	var (
		ctype string
		write func(io.Writer, []analysis.Finding) error
	)
	switch format {
	case "csv":
		ctype, write = "text/csv; charset=utf-8", export.WriteCSV
	case "xlsx":
		ctype, write = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet", export.WriteXLSX
	case "json":
		ctype, write = "application/json", export.WriteJSON
	default:
		apiError(w, http.StatusBadRequest, "format must be csv, xlsx or json")
		return
	}
	w.Header().Set("Content-Type", ctype)
	w.Header().Set("Content-Disposition", `attachment; filename="snpdex-findings.`+format+`"`)
	if err := write(w, fs); err != nil {
		s.log.Error("export failed", "format", format, "err", err)
	}
}

// handleImport accepts a raw data file as a multipart upload.
func (s *Server) handleImport(w http.ResponseWriter, r *http.Request) {
	r.Body = http.MaxBytesReader(w, r.Body, s.cfg.MaxUpload)
	mr, err := r.MultipartReader()
	if err != nil {
		apiError(w, http.StatusBadRequest, "send the file as multipart/form-data with a field named file")
		return
	}
	var part *multipart.Part
	for {
		p, err := mr.NextPart()
		if err != nil {
			apiError(w, uploadStatus(err), "no file field found in the upload")
			return
		}
		if p.FormName() == "file" {
			part = p
			break
		}
	}
	tmp, err := os.CreateTemp(s.cfg.DataDir, ".upload-*")
	if err != nil {
		s.log.Error("storing upload", "err", err)
		apiError(w, http.StatusInternalServerError, "could not store the upload")
		return
	}
	defer func() { _ = os.Remove(tmp.Name()) }()
	_, copyErr := io.Copy(tmp, part)
	if err := tmp.Close(); copyErr == nil {
		copyErr = err
	}
	if copyErr != nil {
		apiError(w, uploadStatus(copyErr), fmt.Sprintf("upload failed: the file is larger than %d MB or the connection broke", s.cfg.MaxUpload>>20))
		return
	}
	g, rep, err := genome.ParseFile(tmp.Name())
	if err != nil {
		writeJSON(w, http.StatusUnprocessableEntity, map[string]any{"error": err.Error(), "report": rep})
		return
	}
	g.Meta.Source = filepath.Base(part.FileName())
	if err := s.store.DB.SaveGenome(r.Context(), g); err != nil {
		s.log.Error("saving genome", "err", err)
		msg := "could not save the genome"
		if store.IsBusy(err) {
			msg = "the database is busy, probably with an update; try again when it finishes"
		}
		apiError(w, http.StatusServiceUnavailable, msg)
		return
	}
	s.store.Invalidate()
	s.log.Info("genome imported", "snps", rep.Imported, "format", rep.Format)
	writeJSON(w, http.StatusOK, map[string]any{"report": rep})
}

func uploadStatus(err error) int {
	var tooBig *http.MaxBytesError
	if errors.As(err, &tooBig) {
		return http.StatusRequestEntityTooLarge
	}
	return http.StatusBadRequest
}

// --- catalogues ------------------------------------------------------------

// catalogStatus is a catalogue with whether the user selected it and what was
// downloaded of it.
type catalogStatus struct {
	catalog.Catalog
	Selected   bool              `json:"selected"`
	Downloaded *store.SourceInfo `json:"downloaded,omitempty"`
}

func (s *Server) catalogStatus(ctx context.Context, snap *store.Snapshot) []catalogStatus {
	selected, err := s.store.DB.SelectedCatalogs(ctx)
	if err != nil {
		s.log.Error("reading the selected catalogues", "err", err)
		selected = catalog.Defaults()
	}
	out := make([]catalogStatus, len(catalog.All))
	for i, c := range catalog.All {
		out[i] = catalogStatus{Catalog: c, Selected: slices.Contains(selected, c.ID)}
		for j := range snap.Sources {
			if snap.Sources[j].Name == c.ID {
				out[i].Downloaded = &snap.Sources[j]
			}
		}
	}
	return out
}

func (s *Server) handleCatalogs(w http.ResponseWriter, r *http.Request) {
	writeJSON(w, http.StatusOK, map[string]any{"catalogs": s.catalogStatus(r.Context(), s.snapshot(r))})
}

// handleCatalogsSave stores which catalogues the next update downloads.
func (s *Server) handleCatalogsSave(w http.ResponseWriter, r *http.Request) {
	var req struct {
		Selected []string `json:"selected"`
	}
	r.Body = http.MaxBytesReader(w, r.Body, 4096)
	if err := json.NewDecoder(r.Body).Decode(&req); err != nil {
		apiError(w, http.StatusBadRequest, "invalid JSON body")
		return
	}
	selected, err := catalog.Normalize(req.Selected)
	if err != nil {
		apiError(w, http.StatusBadRequest, err.Error())
		return
	}
	snap := s.snapshot(r)
	have := func(id string) bool {
		for _, src := range snap.Sources {
			if src.Name == id {
				return true
			}
		}
		return false
	}
	if err := catalog.CheckRequires(selected, have); err != nil {
		apiError(w, http.StatusBadRequest, err.Error())
		return
	}
	if err := s.store.DB.SaveSelectedCatalogs(r.Context(), selected); err != nil {
		s.log.Error("saving the selected catalogues", "err", err)
		msg := "could not save the selection"
		if store.IsBusy(err) {
			msg = "the database is busy, probably with an update; try again when it finishes"
		}
		apiError(w, http.StatusServiceUnavailable, msg)
		return
	}
	writeJSON(w, http.StatusOK, map[string]any{"catalogs": s.catalogStatus(r.Context(), snap)})
}

// --- update ----------------------------------------------------------------

func (s *Server) handleUpdateStatus(w http.ResponseWriter, r *http.Request) {
	writeJSON(w, http.StatusOK, s.updates.status())
}

func (s *Server) handleUpdateStart(w http.ResponseWriter, r *http.Request) {
	var req struct {
		Sources []string `json:"sources"`
	}
	r.Body = http.MaxBytesReader(w, r.Body, 4096)
	if err := json.NewDecoder(r.Body).Decode(&req); err != nil && !errors.Is(err, io.EOF) {
		apiError(w, http.StatusBadRequest, "invalid JSON body")
		return
	}
	sources, err := catalog.Normalize(req.Sources)
	if err != nil {
		apiError(w, http.StatusBadRequest, err.Error())
		return
	}
	if len(sources) == 0 { // the saved selection
		if sources, err = s.store.DB.SelectedCatalogs(r.Context()); err != nil {
			s.log.Error("reading the selected catalogues", "err", err)
			apiError(w, http.StatusInternalServerError, "could not read the selected catalogues")
			return
		}
	}
	if len(sources) == 0 {
		apiError(w, http.StatusBadRequest, "select at least one catalogue to download")
		return
	}
	err = s.updates.start(update.Options{Sources: sources})
	if errors.Is(err, errUpdateRunning) {
		apiError(w, http.StatusConflict, err.Error())
		return
	}
	if err != nil {
		apiError(w, http.StatusInternalServerError, err.Error())
		return
	}
	writeJSON(w, http.StatusAccepted, s.updates.status())
}

func (s *Server) handleUpdateStop(w http.ResponseWriter, r *http.Request) {
	s.updates.stop()
	writeJSON(w, http.StatusAccepted, s.updates.status())
}

// --- ollama ----------------------------------------------------------------

func (s *Server) handleOllamaStatus(w http.ResponseWriter, r *http.Request) {
	models, err := s.ollama.Models(r.Context())
	if err != nil {
		writeJSON(w, http.StatusOK, map[string]any{"available": false, "models": []string{}, "url": s.cfg.OllamaURL})
		return
	}
	writeJSON(w, http.StatusOK, map[string]any{"available": true, "models": models, "url": s.cfg.OllamaURL})
}

// sse writes server-sent events.
type sse struct {
	w http.ResponseWriter
	f http.Flusher
}

func newSSE(w http.ResponseWriter) (*sse, bool) {
	f, ok := w.(http.Flusher)
	if !ok {
		return nil, false
	}
	h := w.Header()
	h.Set("Content-Type", "text/event-stream")
	h.Set("Cache-Control", "no-cache")
	h.Set("X-Accel-Buffering", "no")
	w.WriteHeader(http.StatusOK)
	f.Flush()
	return &sse{w, f}, true
}

func (e *sse) send(v any) error {
	b, err := json.Marshal(v)
	if err != nil {
		return err
	}
	if _, err := fmt.Fprintf(e.w, "data: %s\n\n", b); err != nil {
		return err
	}
	e.f.Flush()
	return nil
}

const ollamaTimeout = 5 * time.Minute

func (s *Server) stream(w http.ResponseWriter, r *http.Request, run func(ctx context.Context, onToken func(string) error) error) {
	ev, ok := newSSE(w)
	if !ok {
		apiError(w, http.StatusInternalServerError, "streaming is not supported")
		return
	}
	ctx, cancel := context.WithTimeout(r.Context(), ollamaTimeout)
	defer cancel()
	err := run(ctx, func(tok string) error { return ev.send(map[string]string{"token": tok}) })
	if err != nil {
		if r.Context().Err() == nil {
			_ = ev.send(map[string]string{"error": err.Error()})
		}
		return
	}
	_ = ev.send(map[string]bool{"done": true})
}

func (s *Server) handleOllamaExplain(w http.ResponseWriter, r *http.Request) {
	var req struct {
		ID    string `json:"id"`
		Model string `json:"model"`
	}
	r.Body = http.MaxBytesReader(w, r.Body, 4096)
	if err := json.NewDecoder(r.Body).Decode(&req); err != nil {
		apiError(w, http.StatusBadRequest, "invalid JSON body")
		return
	}
	if !ollama.ValidModel(req.Model) {
		apiError(w, http.StatusBadRequest, "choose a model")
		return
	}
	f, ok := s.snapshot(r).Finding(req.ID)
	if !ok {
		apiError(w, http.StatusNotFound, "no finding "+req.ID)
		return
	}
	prompt := ollama.ExplainPrompt(f)
	s.stream(w, r, func(ctx context.Context, onToken func(string) error) error {
		return s.ollama.Generate(ctx, req.Model, prompt, onToken)
	})
}

const (
	maxChatMessages = 30
	maxChatChars    = 4000
	chatContextSize = 25
)

func (s *Server) handleOllamaChat(w http.ResponseWriter, r *http.Request) {
	var req struct {
		Model    string           `json:"model"`
		Messages []ollama.Message `json:"messages"`
	}
	r.Body = http.MaxBytesReader(w, r.Body, 256<<10)
	if err := json.NewDecoder(r.Body).Decode(&req); err != nil {
		apiError(w, http.StatusBadRequest, "invalid JSON body")
		return
	}
	if !ollama.ValidModel(req.Model) {
		apiError(w, http.StatusBadRequest, "choose a model")
		return
	}
	if len(req.Messages) == 0 || len(req.Messages) > maxChatMessages {
		apiError(w, http.StatusBadRequest, fmt.Sprintf("send between 1 and %d messages", maxChatMessages))
		return
	}
	for _, m := range req.Messages {
		if m.Role != "user" && m.Role != "assistant" {
			apiError(w, http.StatusBadRequest, "message roles must be user or assistant")
			return
		}
		if len(m.Content) > maxChatChars {
			apiError(w, http.StatusBadRequest, fmt.Sprintf("messages are limited to %d characters", maxChatChars))
			return
		}
	}
	// The context comes from the server's own findings, never from the client.
	fs := s.snapshot(r).Findings
	top := fs[:min(chatContextSize, len(fs))]
	msgs := append([]ollama.Message{ollama.ChatSystem(top)}, req.Messages...)
	s.stream(w, r, func(ctx context.Context, onToken func(string) error) error {
		return s.ollama.Chat(ctx, req.Model, msgs, onToken)
	})
}

// --- metrics ---------------------------------------------------------------

func (s *Server) handleMetrics(w http.ResponseWriter, r *http.Request) {
	snap := s.snapshot(r)
	w.Header().Set("Content-Type", "text/plain; version=0.0.4; charset=utf-8")
	running := 0.0
	if s.updates.running() {
		running = 1
	}
	s.metrics.write(w, []gauge{
		{"snpdex_genome_snps", "SNPs in the imported genome.", float64(snap.Genome.Len())},
		{"snpdex_findings", "Findings for the imported genome.", float64(len(snap.Findings))},
		{"snpdex_update_running", "1 while a reference data update runs.", running},
	})
}
