package store

import (
	"context"
	"fmt"
	"sync"
	"time"

	"github.com/frostyslav/snpdex/internal/analysis"
	"github.com/frostyslav/snpdex/internal/genome"
)

// Snapshot is an immutable view of the matched data. Callers must not modify it.
type Snapshot struct {
	Generation  int64
	Genome      *genome.Genome
	Findings    []analysis.Finding // sorted by importance, highest first
	ByID        map[string]int     // index into Findings
	Stats       analysis.Stats
	Chromosomes []string
	Sources     []SourceInfo
	Err         error // set when the last rebuild failed; the data is from before it
}

// Finding returns the finding with the given ID.
func (s *Snapshot) Finding(id string) (analysis.Finding, bool) {
	i, ok := s.ByID[id]
	if !ok {
		return analysis.Finding{}, false
	}
	return s.Findings[i], true
}

// Store caches the findings and rebuilds them when the database changes,
// including changes made by another process.
type Store struct {
	DB *DB
	// CheckInterval limits how often the database is asked whether it changed.
	CheckInterval time.Duration

	mu        sync.Mutex
	snap      *Snapshot
	lastCheck time.Time
}

// Open opens the database in dir and wraps it in a Store.
func Open(dir string) (*Store, error) {
	db, err := OpenDB(dir)
	if err != nil {
		return nil, err
	}
	return &Store{DB: db, CheckInterval: time.Second}, nil
}

// Close closes the database.
func (s *Store) Close() error { return s.DB.Close() }

// Invalidate makes the next Snapshot check the database at once. Call it
// after writing through the same Store.
func (s *Store) Invalidate() {
	s.mu.Lock()
	s.lastCheck = time.Time{}
	s.mu.Unlock()
}

// Snapshot returns the current findings, rebuilding them if the database
// changed. A failed rebuild keeps the previous data and reports the error in
// Snapshot.Err.
func (s *Store) Snapshot(ctx context.Context) *Snapshot {
	s.mu.Lock()
	defer s.mu.Unlock()
	if s.snap != nil && time.Since(s.lastCheck) < s.CheckInterval {
		return s.snap
	}
	s.lastCheck = time.Now()
	gen, err := s.DB.Generation(ctx)
	if err != nil {
		return s.failed(err)
	}
	if s.snap != nil && s.snap.Generation == gen && s.snap.Err == nil {
		return s.snap
	}
	snap, err := s.build(ctx, gen)
	if err != nil {
		return s.failed(err)
	}
	s.snap = snap
	return snap
}

func (s *Store) failed(err error) *Snapshot {
	if s.snap == nil {
		return &Snapshot{ByID: map[string]int{}, Err: err}
	}
	cp := *s.snap
	cp.Err = err
	return &cp
}

func (s *Store) build(ctx context.Context, gen int64) (*Snapshot, error) {
	g, err := s.DB.LoadGenome(ctx)
	if err != nil {
		return nil, fmt.Errorf("loading genome: %w", err)
	}
	cv, err := s.DB.ClinVarForGenome(ctx)
	if err != nil {
		return nil, fmt.Errorf("loading ClinVar: %w", err)
	}
	pgx, err := s.DB.ClinPGxForGenome(ctx)
	if err != nil {
		return nil, fmt.Errorf("loading ClinPGx: %w", err)
	}
	gw, err := s.DB.GWASForGenome(ctx)
	if err != nil {
		return nil, fmt.Errorf("loading GWAS Catalog: %w", err)
	}
	srcs, err := s.DB.Sources(ctx)
	if err != nil {
		return nil, fmt.Errorf("loading sources: %w", err)
	}
	ref := &analysis.Reference{}
	if ref.Categories, err = s.DB.TraitCategories(ctx); err != nil {
		return nil, fmt.Errorf("loading trait categories: %w", err)
	}
	if ref.Inheritance, err = s.DB.Inheritance(ctx); err != nil {
		return nil, fmt.Errorf("loading inheritance: %w", err)
	}
	if ref.Validity, err = s.DB.ClinGen(ctx); err != nil {
		return nil, fmt.Errorf("loading ClinGen: %w", err)
	}
	if ref.SNPedia, err = s.DB.SNPediaForGenome(ctx); err != nil {
		return nil, fmt.Errorf("loading SNPedia: %w", err)
	}
	fs, chk := analysis.BuildWith(g, cv, pgx, gw, ref)
	byID := make(map[string]int, len(fs))
	for i := range fs {
		byID[fs[i].ID] = i
	}
	return &Snapshot{
		Generation:  gen,
		Genome:      g,
		Findings:    fs,
		ByID:        byID,
		Stats:       analysis.Summarize(fs, g, chk),
		Chromosomes: analysis.Chromosomes(fs),
		Sources:     srcs,
	}, nil
}
