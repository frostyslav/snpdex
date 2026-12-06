// Package server is snpdex's HTTP interface: a JSON API and the embedded web UI.
package server

import (
	"context"
	"embed"
	"encoding/json"
	"errors"
	"io/fs"
	"log/slog"
	"net"
	"net/http"
	"time"

	"github.com/frostyslav/snpdex/internal/ollama"
	"github.com/frostyslav/snpdex/internal/store"
	"github.com/frostyslav/snpdex/internal/update"
)

//go:embed web
var webFS embed.FS

// Config holds the server's settings.
type Config struct {
	Addr         string
	Version      string
	DataDir      string // for temporary downloads
	OllamaURL    string
	UserAgent    string            // sent when downloading reference data
	URLs         map[string]string // catalogue ID to a download location that replaces the default
	MaxUpload    int64             // largest accepted raw data upload, in bytes
	Metrics      bool              // serve /metrics
	AllowedHosts []string          // extra Host header values to accept; "*" accepts any
}

// Server serves the API and UI.
type Server struct {
	cfg     Config
	store   *store.Store
	ollama  *ollama.Client
	log     *slog.Logger
	metrics *metrics
	updates *updateJob
	general *limiter
	heavy   *limiter

	baseCtx context.Context
	handler http.Handler
}

// New builds a server. ctx bounds background work such as updates.
func New(ctx context.Context, cfg Config, st *store.Store, log *slog.Logger) *Server {
	if cfg.MaxUpload <= 0 {
		cfg.MaxUpload = 256 << 20
	}
	s := &Server{
		cfg:     cfg,
		store:   st,
		ollama:  ollama.New(cfg.OllamaURL),
		log:     log,
		metrics: newMetrics(),
		general: newLimiter(50, 100),
		heavy:   newLimiter(2, 6),
		baseCtx: ctx,
	}
	s.updates = newUpdateJob(s)
	s.handler = s.routes()
	return s
}

func (s *Server) newUpdater() *update.Updater {
	u := update.New(s.store.DB, s.cfg.UserAgent, s.cfg.DataDir)
	for id, url := range s.cfg.URLs {
		if url != "" {
			u.URLs[id] = url
		}
	}
	return u
}

// Handler returns the root handler.
func (s *Server) Handler() http.Handler { return s.handler }

func (s *Server) routes() http.Handler {
	mux := http.NewServeMux()

	web := mustSub(webFS, "web")
	mux.Handle("GET /{$}", http.FileServerFS(web))
	mux.Handle("GET /static/", http.StripPrefix("/static/", http.FileServerFS(mustSub(web, "static"))))

	api := func(pattern string, h http.HandlerFunc, heavy bool) {
		var handler http.Handler = h
		if heavy {
			handler = s.heavy.wrap(handler)
		} else {
			handler = s.general.wrap(handler)
		}
		mux.Handle(pattern, handler)
	}
	api("GET /api/health", s.handleHealth, false)
	api("GET /api/status", s.handleStatus, false)
	api("GET /api/facets", s.handleFacets, false)
	api("GET /api/findings", s.handleFindings, false)
	api("GET /api/findings/{id}", s.handleFinding, false)
	api("GET /api/export", s.handleExport, true)
	api("POST /api/import", s.handleImport, true)
	api("GET /api/catalogs", s.handleCatalogs, false)
	api("PUT /api/catalogs", s.handleCatalogsSave, false)
	api("GET /api/update", s.handleUpdateStatus, false)
	api("POST /api/update", s.handleUpdateStart, true)
	api("DELETE /api/update", s.handleUpdateStop, true)
	api("GET /api/ollama/status", s.handleOllamaStatus, false)
	api("POST /api/ollama/explain", s.handleOllamaExplain, true)
	api("POST /api/ollama/chat", s.handleOllamaChat, true)
	if s.cfg.Metrics {
		mux.HandleFunc("GET /metrics", s.handleMetrics)
	}
	mux.HandleFunc("/api/", func(w http.ResponseWriter, r *http.Request) {
		apiError(w, http.StatusNotFound, "not found")
	})

	var h http.Handler = mux
	h = s.sameOrigin(h)
	h = s.checkHost(h)
	h = securityHeaders(h)
	h = s.instrument(h)
	h = s.recoverPanic(h)
	return h
}

func mustSub(f fs.FS, dir string) fs.FS {
	sub, err := fs.Sub(f, dir)
	if err != nil {
		panic(err)
	}
	return sub
}

// Serve serves on ln until ctx ends, then shuts down gracefully.
func (s *Server) Serve(ctx context.Context, ln net.Listener) error {
	srv := &http.Server{
		Handler:           s.handler,
		ReadHeaderTimeout: 10 * time.Second,
		IdleTimeout:       2 * time.Minute,
	}
	errc := make(chan error, 1)
	go func() { errc <- srv.Serve(ln) }()
	select {
	case err := <-errc:
		return err
	case <-ctx.Done():
	}
	s.updates.stop()
	shutdown, cancel := context.WithTimeout(context.Background(), 10*time.Second)
	defer cancel()
	if err := srv.Shutdown(shutdown); err != nil {
		return err
	}
	if err := <-errc; err != nil && !errors.Is(err, http.ErrServerClosed) {
		return err
	}
	return nil
}

func writeJSON(w http.ResponseWriter, status int, v any) {
	w.Header().Set("Content-Type", "application/json; charset=utf-8")
	w.WriteHeader(status)
	_ = json.NewEncoder(w).Encode(v)
}

func apiError(w http.ResponseWriter, status int, msg string) {
	writeJSON(w, status, map[string]string{"error": msg})
}
