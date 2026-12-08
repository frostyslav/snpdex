// Package update downloads the reference data and loads it into the store.
package update

import (
	"bytes"
	"compress/gzip"
	"context"
	"crypto/md5" //nolint:gosec // ClinVar publishes MD5 checksums; this detects corrupt downloads, not tampering
	"crypto/sha256"
	"encoding/hex"
	"errors"
	"fmt"
	"io"
	"net/http"
	"os"
	"path/filepath"
	"strings"
	"sync"
	"time"

	"github.com/frostyslav/snpdex/internal/catalog"
	"github.com/frostyslav/snpdex/internal/clingen"
	"github.com/frostyslav/snpdex/internal/clinpgx"
	"github.com/frostyslav/snpdex/internal/clinvar"
	"github.com/frostyslav/snpdex/internal/efo"
	"github.com/frostyslav/snpdex/internal/gwas"
	"github.com/frostyslav/snpdex/internal/medgen"
	"github.com/frostyslav/snpdex/internal/snpedia"
	"github.com/frostyslav/snpdex/internal/store"
)

// Download size limits, well above the current sizes. A download that grows
// past its limit is stopped, so a wrong URL cannot fill the disk.
const (
	maxClinVar = 4 << 30  // about 200 MB
	maxClinPGx = 64 << 20 // about 1.2 MB
	maxGWAS    = 1 << 30  // about 75 MB
	maxEFO     = 1 << 30  // about 20 MB
	maxMedGen  = 2 << 30  // about 18 MB
	maxClinGen = 64 << 20 // about 1.1 MB
	maxSNPedia = 1 << 30  // about 27 MB, compressed
	// maxSNPediaDB limits the unpacked database, which is about 167 MB.
	maxSNPediaDB = 2 << 30
)

// Progress is a snapshot of a running update.
type Progress struct {
	State   string `json:"state"`            // idle, running, done, failed, cancelled
	Source  string `json:"source,omitempty"` // the source being processed
	Step    string `json:"step,omitempty"`   // downloading, verifying, importing
	Bytes   int64  `json:"bytes"`
	Total   int64  `json:"total"` // -1 when unknown
	Records int    `json:"records"`
	Message string `json:"message,omitempty"`
	Done    []Done `json:"done,omitempty"`
}

// Done reports one finished source.
type Done struct {
	Source  string `json:"source"`
	Version string `json:"version"`
	Records int    `json:"records"`
}

// Options selects what to update.
type Options struct {
	// Sources lists catalogue IDs from the catalog package. Empty means the
	// catalogues the user selected, or the defaults if none were selected.
	Sources []string
	// Files maps a catalogue ID to a local copy of its file, which is
	// imported instead of downloading.
	Files map[string]string
}

// Updater downloads and imports the reference data.
type Updater struct {
	DB        *store.DB
	HTTP      *http.Client
	UserAgent string
	// URLs overrides the default download location of a catalogue, by ID.
	URLs    map[string]string
	TempDir string // where downloads are kept until imported; must be writable

	mu   sync.Mutex
	prog Progress
	emit func(Progress)
}

// New returns an Updater with the default sources.
func New(db *store.DB, userAgent, tempDir string) *Updater {
	return &Updater{
		DB:        db,
		HTTP:      &http.Client{Timeout: 30 * time.Minute},
		UserAgent: userAgent,
		URLs:      map[string]string{},
		TempDir:   tempDir,
	}
}

// URL returns where the catalogue is downloaded from.
func (u *Updater) URL(id string) string {
	if v := u.URLs[id]; v != "" {
		return v
	}
	c, _ := catalog.ByID(id)
	return c.URL
}

func (u *Updater) set(fn func(*Progress)) {
	u.mu.Lock()
	fn(&u.prog)
	p := u.prog
	p.Done = append([]Done(nil), u.prog.Done...)
	emit := u.emit
	u.mu.Unlock()
	if emit != nil {
		emit(p)
	}
}

// Run updates the selected sources in order. report receives progress; it may
// be nil. A failure leaves the stored data of the failed source unchanged.
func (u *Updater) Run(ctx context.Context, opt Options, report func(Progress)) error {
	u.mu.Lock()
	u.prog = Progress{State: "running", Total: -1}
	u.emit = report
	u.mu.Unlock()

	sources := opt.Sources
	if len(sources) == 0 {
		var err error
		if sources, err = u.DB.SelectedCatalogs(ctx); err != nil {
			u.fail(err)
			return fmt.Errorf("reading the selected catalogues: %w", err)
		}
	}
	sources, err := catalog.Normalize(sources) // known IDs, in download order
	if err != nil {
		u.fail(err)
		return err
	}
	for _, src := range sources {
		d, err := u.importers()[src](ctx, opt.Files[src])
		if err != nil {
			u.fail(err)
			return fmt.Errorf("%s: %w", src, err)
		}
		u.set(func(p *Progress) { p.Done = append(p.Done, d) })
	}
	u.set(func(p *Progress) { p.State, p.Source, p.Step = "done", "", "" })
	return nil
}

// fail records the end of an update that stopped with err.
func (u *Updater) fail(err error) {
	state := "failed"
	if errors.Is(err, context.Canceled) {
		state = "cancelled"
	}
	u.set(func(p *Progress) { p.State, p.Message = state, err.Error() })
}

// importers maps each catalogue ID to the function that downloads (or, given a
// file name, reads) and imports it. Every ID in catalog.All needs an entry.
func (u *Updater) importers() map[string]func(ctx context.Context, file string) (Done, error) {
	return map[string]func(context.Context, string) (Done, error){
		catalog.ClinVar: u.clinVar,
		catalog.ClinPGx: u.clinPGx,
		catalog.GWAS:    u.gwas,
		catalog.EFO:     u.efo,
		catalog.MedGen:  u.medGen,
		catalog.ClinGen: u.clinGen,
		catalog.SNPedia: u.snpedia,
	}
}

// countingReader reports bytes read.
type countingReader struct {
	r  io.Reader
	fn func(n int64)
	n  int64
}

func (c *countingReader) Read(b []byte) (int, error) {
	n, err := c.r.Read(b)
	c.n += int64(n)
	c.fn(c.n)
	return n, err
}

func (u *Updater) get(ctx context.Context, url string) (*http.Response, error) {
	req, err := http.NewRequestWithContext(ctx, http.MethodGet, url, nil)
	if err != nil {
		return nil, err
	}
	req.Header.Set("User-Agent", u.UserAgent)
	res, err := u.HTTP.Do(req)
	if err != nil {
		return nil, err
	}
	if res.StatusCode != http.StatusOK {
		_ = res.Body.Close()
		return nil, fmt.Errorf("GET %s: %s", url, res.Status)
	}
	return res, nil
}

// errTooLarge reports a download that exceeded its limit.
var errTooLarge = errors.New("the download is larger than expected; check the URL")

// download saves url to a temporary file and returns its path and MD5. It
// stops with an error once more than limit bytes arrive.
func (u *Updater) download(ctx context.Context, source, url string, limit int64) (string, string, error) {
	res, err := u.get(ctx, url)
	if err != nil {
		return "", "", err
	}
	defer func() { _ = res.Body.Close() }()
	if res.ContentLength > limit {
		return "", "", fmt.Errorf("%s: %w (%d bytes)", url, errTooLarge, res.ContentLength)
	}
	tmp, err := os.CreateTemp(u.TempDir, ".download-*")
	if err != nil {
		return "", "", err
	}
	h := md5.New() //nolint:gosec // see the import comment
	u.set(func(p *Progress) {
		p.Source, p.Step, p.Bytes, p.Total, p.Records = source, "downloading", 0, res.ContentLength, 0
	})
	cr := &countingReader{r: res.Body, fn: func(n int64) {
		if n%(1<<20) < 32<<10 { // about once per MB
			u.set(func(p *Progress) { p.Bytes = n })
		}
	}}
	n, err := io.Copy(io.MultiWriter(tmp, h), io.LimitReader(cr, limit+1))
	if err == nil && n > limit {
		err = errTooLarge
	}
	if cerr := tmp.Close(); err == nil {
		err = cerr
	}
	if err != nil {
		_ = os.Remove(tmp.Name())
		return "", "", fmt.Errorf("downloading %s: %w", url, err)
	}
	u.set(func(p *Progress) { p.Bytes = cr.n })
	return tmp.Name(), hex.EncodeToString(h.Sum(nil)), nil
}

// expectedMD5 fetches ClinVar's .md5 file: "<hash>  <name>".
func (u *Updater) expectedMD5(ctx context.Context, url string) (string, error) {
	res, err := u.get(ctx, url+".md5")
	if err != nil {
		return "", err
	}
	defer func() { _ = res.Body.Close() }()
	b, err := io.ReadAll(io.LimitReader(res.Body, 4096))
	if err != nil {
		return "", err
	}
	f := strings.Fields(string(b))
	if len(f) == 0 || len(f[0]) != 32 {
		return "", fmt.Errorf("unexpected checksum file at %s.md5", url)
	}
	return strings.ToLower(f[0]), nil
}

func (u *Updater) clinVar(ctx context.Context, file string) (Done, error) {
	src := store.SourceInfo{URL: u.URL(catalog.ClinVar), UpdatedAt: time.Now()}
	path := file
	if path == "" {
		want, err := u.expectedMD5(ctx, u.URL(catalog.ClinVar))
		if err != nil {
			return Done{}, fmt.Errorf("fetching checksum: %w", err)
		}
		var got string
		path, got, err = u.download(ctx, store.SourceClinVar, u.URL(catalog.ClinVar), maxClinVar)
		if err != nil {
			return Done{}, err
		}
		defer func() { _ = os.Remove(path) }()
		if got != want {
			return Done{}, fmt.Errorf("checksum mismatch: downloaded %s, ClinVar lists %s; try again", got, want)
		}
	} else {
		src.URL = "file://" + filepath.Base(file)
	}

	f, err := os.Open(path)
	if err != nil {
		return Done{}, err
	}
	defer func() { _ = f.Close() }()
	var r io.Reader = f
	if gz, err := gzip.NewReader(f); err == nil {
		defer func() { _ = gz.Close() }()
		r = gz
	} else if _, serr := f.Seek(0, io.SeekStart); serr != nil {
		return Done{}, serr
	}

	u.set(func(p *Progress) { p.Source, p.Step, p.Records = store.SourceClinVar, "importing", 0 })
	kept := 0
	n, err := u.DB.ReplaceClinVar(ctx, src, func(add func(*clinvar.Record) error) (string, error) {
		h, _, err := clinvar.Parse(r, func(rec *clinvar.Record) error {
			if kept++; kept%5000 == 0 {
				if err := ctx.Err(); err != nil {
					return err
				}
				u.set(func(p *Progress) { p.Records = kept })
			}
			return add(rec)
		})
		if err != nil {
			return "", err
		}
		if h.Reference != "" && !strings.EqualFold(h.Reference, "GRCh37") {
			return "", fmt.Errorf("this ClinVar file is on %s; snpdex needs the GRCh37 release, which matches chip files", h.Reference)
		}
		src.Version = h.FileDate
		return h.FileDate, nil
	})
	if err != nil {
		return Done{}, err
	}
	u.set(func(p *Progress) { p.Records = n })
	return Done{Source: store.SourceClinVar, Version: src.Version, Records: n}, nil
}

func (u *Updater) clinPGx(ctx context.Context, file string) (Done, error) {
	src := store.SourceInfo{URL: u.URL(catalog.ClinPGx), UpdatedAt: time.Now()}
	var data []byte
	var err error
	if file != "" {
		src.URL = "file://" + filepath.Base(file)
		data, err = os.ReadFile(file)
	} else {
		var path string
		path, _, err = u.download(ctx, store.SourceClinPGx, u.URL(catalog.ClinPGx), maxClinPGx)
		if err == nil {
			defer func() { _ = os.Remove(path) }()
			data, err = os.ReadFile(path)
		}
	}
	if err != nil {
		return Done{}, err
	}
	u.set(func(p *Progress) { p.Source, p.Step, p.Records = store.SourceClinPGx, "importing", 0 })
	rel, err := clinpgx.ReadZip(bytes.NewReader(data), int64(len(data)))
	if err != nil {
		return Done{}, err
	}
	src.Version = rel.Created
	n, err := u.DB.ReplaceClinPGx(ctx, src, rel.Annotations)
	if err != nil {
		return Done{}, err
	}
	u.set(func(p *Progress) { p.Records = n })
	return Done{Source: store.SourceClinPGx, Version: rel.Created, Records: n}, nil
}

func (u *Updater) gwas(ctx context.Context, file string) (Done, error) {
	src := store.SourceInfo{URL: u.URL(catalog.GWAS), UpdatedAt: time.Now()}
	path := file
	if path == "" {
		var err error
		path, _, err = u.download(ctx, store.SourceGWAS, u.URL(catalog.GWAS), maxGWAS)
		if err != nil {
			return Done{}, err
		}
		defer func() { _ = os.Remove(path) }()
	} else {
		src.URL = "file://" + filepath.Base(file)
	}
	f, err := os.Open(path)
	if err != nil {
		return Done{}, err
	}
	defer func() { _ = f.Close() }()
	fi, err := f.Stat()
	if err != nil {
		return Done{}, err
	}
	u.set(func(p *Progress) { p.Source, p.Step, p.Records = store.SourceGWAS, "importing", 0 })
	kept := 0
	n, err := u.DB.ReplaceGWAS(ctx, src, func(add func(*gwas.Association) error) (string, error) {
		rel, err := gwas.ReadZip(f, fi.Size(), func(a *gwas.Association) error {
			if kept++; kept%5000 == 0 {
				if err := ctx.Err(); err != nil {
					return err
				}
				u.set(func(p *Progress) { p.Records = kept })
			}
			return add(a)
		})
		if err != nil {
			return "", err
		}
		src.Version = rel.Created
		return rel.Created, nil
	})
	if err != nil {
		return Done{}, err
	}
	u.set(func(p *Progress) { p.Records = n })
	return Done{Source: store.SourceGWAS, Version: src.Version, Records: n}, nil
}

// fetch returns the path of a catalogue's file: file itself when given,
// otherwise a download. The release has no version of its own, so the source
// gets the date of the download or of the local file. The returned function
// removes a downloaded file.
func (u *Updater) fetch(ctx context.Context, id, file string, limit int64) (string, store.SourceInfo, func(), error) {
	src := store.SourceInfo{URL: u.URL(id), Version: time.Now().Format("2006-01-02"), UpdatedAt: time.Now()}
	if file != "" {
		fi, err := os.Stat(file)
		if err != nil {
			return "", src, func() {}, err
		}
		src.URL, src.Version = "file://"+filepath.Base(file), fi.ModTime().Format("2006-01-02")
		return file, src, func() {}, nil
	}
	path, _, err := u.download(ctx, id, src.URL, limit)
	if err != nil {
		return "", src, func() {}, err
	}
	return path, src, func() { _ = os.Remove(path) }, nil
}

func (u *Updater) importing(id string) {
	u.set(func(p *Progress) { p.Source, p.Step, p.Records = id, "importing", 0 })
}

func (u *Updater) efo(ctx context.Context, file string) (Done, error) {
	path, src, cleanup, err := u.fetch(ctx, catalog.EFO, file, maxEFO)
	if err != nil {
		return Done{}, err
	}
	defer cleanup()
	f, err := os.Open(path)
	if err != nil {
		return Done{}, err
	}
	defer func() { _ = f.Close() }()
	u.importing(catalog.EFO)
	ms, err := efo.Parse(f)
	if err != nil {
		return Done{}, err
	}
	n, err := u.DB.ReplaceTraitCategories(ctx, src, ms)
	if err != nil {
		return Done{}, err
	}
	u.set(func(p *Progress) { p.Records = n })
	return Done{Source: catalog.EFO, Version: src.Version, Records: n}, nil
}

func (u *Updater) medGen(ctx context.Context, file string) (Done, error) {
	path, src, cleanup, err := u.fetch(ctx, catalog.MedGen, file, maxMedGen)
	if err != nil {
		return Done{}, err
	}
	defer cleanup()
	f, err := os.Open(path)
	if err != nil {
		return Done{}, err
	}
	defer func() { _ = f.Close() }()
	u.importing(catalog.MedGen)
	ins, err := medgen.Parse(f)
	if err != nil {
		return Done{}, err
	}
	n, err := u.DB.ReplaceInheritance(ctx, src, ins)
	if err != nil {
		return Done{}, err
	}
	u.set(func(p *Progress) { p.Records = n })
	return Done{Source: catalog.MedGen, Version: src.Version, Records: n}, nil
}

func (u *Updater) clinGen(ctx context.Context, file string) (Done, error) {
	path, src, cleanup, err := u.fetch(ctx, catalog.ClinGen, file, maxClinGen)
	if err != nil {
		return Done{}, err
	}
	defer cleanup()
	data, err := os.ReadFile(path)
	if err != nil {
		return Done{}, err
	}
	u.importing(catalog.ClinGen)
	cs, err := clingen.Parse(bytes.NewReader(data))
	if err != nil {
		return Done{}, err
	}
	if d := clingen.Created(data); d != "" {
		src.Version = d
	}
	n, err := u.DB.ReplaceClinGen(ctx, src, cs)
	if err != nil {
		return Done{}, err
	}
	u.set(func(p *Progress) { p.Records = n })
	return Done{Source: catalog.ClinGen, Version: src.Version, Records: n}, nil
}

// snpedia imports SNPedia's genotype ratings. The download is a gzipped SQLite
// file; a local file may be gzipped or not. A download from the default
// address is checked against the checksum of the pinned release.
func (u *Updater) snpedia(ctx context.Context, file string) (Done, error) {
	path, src, cleanup, err := u.fetch(ctx, catalog.SNPedia, file, maxSNPedia)
	if err != nil {
		return Done{}, err
	}
	defer cleanup()
	if file == "" && u.URL(catalog.SNPedia) == catalog.SNPediaURL {
		got, err := fileSHA256(path)
		if err != nil {
			return Done{}, err
		}
		if got != catalog.SNPediaSHA256 {
			return Done{}, fmt.Errorf("checksum mismatch: downloaded %s, expected %s; try again", got, catalog.SNPediaSHA256)
		}
	}
	db, unpacked, err := u.unpackSNPedia(path)
	if err != nil {
		return Done{}, err
	}
	defer unpacked()
	u.importing(catalog.SNPedia)
	var gs []snpedia.Genotype
	rel, err := snpedia.ReadDB(db, func(g *snpedia.Genotype) error {
		if len(gs)%1000 == 0 {
			if err := ctx.Err(); err != nil {
				return err
			}
			n := len(gs)
			u.set(func(p *Progress) { p.Records = n })
		}
		gs = append(gs, *g)
		return nil
	})
	if err != nil {
		return Done{}, err
	}
	if len(gs) == 0 {
		return Done{}, snpedia.ErrNoGenotypes
	}
	if rel.Version != "" {
		src.Version = rel.Version
	}
	n, err := u.DB.ReplaceSNPedia(ctx, src, gs)
	if err != nil {
		return Done{}, err
	}
	u.set(func(p *Progress) { p.Records = n })
	return Done{Source: catalog.SNPedia, Version: src.Version, Records: n}, nil
}

// unpackSNPedia returns the path of the SQLite file inside path, which may be
// gzipped, and a function that removes any file it made.
func (u *Updater) unpackSNPedia(path string) (string, func(), error) {
	f, err := os.Open(path)
	if err != nil {
		return "", func() {}, err
	}
	defer func() { _ = f.Close() }()
	gzr, err := gzip.NewReader(f)
	if err != nil {
		return path, func() {}, nil // not gzipped: use it as it is
	}
	defer func() { _ = gzr.Close() }()
	tmp, err := os.CreateTemp(u.TempDir, ".snpedia-*.sqlite")
	if err != nil {
		return "", func() {}, err
	}
	remove := func() { _ = os.Remove(tmp.Name()) }
	n, err := io.Copy(tmp, io.LimitReader(gzr, maxSNPediaDB+1))
	if err == nil && n > maxSNPediaDB {
		err = errTooLarge
	}
	if cerr := tmp.Close(); err == nil {
		err = cerr
	}
	if err != nil {
		remove()
		return "", func() {}, fmt.Errorf("unpacking the SNPedia file: %w", err)
	}
	return tmp.Name(), remove, nil
}

func fileSHA256(path string) (string, error) {
	f, err := os.Open(path)
	if err != nil {
		return "", err
	}
	defer func() { _ = f.Close() }()
	h := sha256.New()
	if _, err := io.Copy(h, f); err != nil {
		return "", err
	}
	return hex.EncodeToString(h.Sum(nil)), nil
}
