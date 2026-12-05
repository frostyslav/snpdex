package genome

import (
	"archive/zip"
	"bufio"
	"compress/gzip"
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"regexp"
	"sort"
	"strconv"
	"strings"
	"time"
)

// Report summarizes what an import did. Counts are per data row.
type Report struct {
	Format         Format   `json:"format"`
	Build          string   `json:"build,omitempty"`
	Rows           int      `json:"rows"`
	Imported       int      `json:"imported"`
	NoCalls        int      `json:"no_calls"`
	Indels         int      `json:"indels"`
	Duplicates     int      `json:"duplicates"`
	Malformed      int      `json:"malformed"`
	InvalidAlleles int      `json:"invalid_alleles"`
	NonRS          int      `json:"non_rs_ids"`
	Warnings       []string `json:"warnings,omitempty"`
}

func (r *Report) warnf(format string, args ...any) {
	if len(r.Warnings) < 20 {
		r.Warnings = append(r.Warnings, fmt.Sprintf(format, args...))
	}
}

// maxMalformedRatio is the share of unreadable rows above which an import
// fails. A few bad rows are tolerated, but a larger share means the file was
// cut off or is not a raw data file.
const maxMalformedRatio = 0.05

var (
	reBuild37 = regexp.MustCompile(`(?i)build\s*37|grch\s*37|hg\s*19|ncbi\s*37`)
	reBuild36 = regexp.MustCompile(`(?i)build\s*36|ncbi\s*36|hg\s*18`)
	reBuild38 = regexp.MustCompile(`(?i)build\s*38|grch\s*38|hg\s*38`)
)

// detectBuild reads the genome build from a file's comment header. Current
// downloads from all supported vendors use GRCh37. A header that names only
// another build is reported, but never blocks the import: snpdex matches by
// rsID, which does not depend on the build.
func detectBuild(comments []string) (build, warning string) {
	text := strings.Join(comments, "\n")
	switch {
	case reBuild37.MatchString(text):
		return "GRCh37", ""
	case reBuild36.MatchString(text):
		return "NCBI36", "file is on genome build 36; rsID matching still works, but the positions shown are not GRCh37"
	case reBuild38.MatchString(text):
		return "GRCh38", "file is on genome build 38; rsID matching still works, but the positions shown are not GRCh37"
	}
	return "", ""
}

func detectBrand(comments []string) Format {
	text := strings.ToLower(strings.Join(comments, "\n"))
	switch {
	case strings.Contains(text, "23andme"):
		return Format23andMe
	case strings.Contains(text, "ancestrydna"), strings.Contains(text, "ancestry.com"):
		return FormatAncestry
	case strings.Contains(text, "myheritage"), strings.Contains(text, "familytreedna"):
		return FormatMyHeritage
	}
	return FormatUnknown
}

// normalizeChrom maps vendor chromosome labels to 1-22, X, Y and MT. AncestryDNA
// numbers the sex chromosomes and the mitochondrion 23 to 26, with 25 being the
// X pseudoautosomal regions.
func normalizeChrom(c string) string {
	c = strings.ToUpper(strings.TrimSpace(c))
	c = strings.TrimPrefix(c, "CHR")
	switch c {
	case "23", "25", "XY":
		return "X"
	case "24":
		return "Y"
	case "26", "M", "MITO", "MITOCHONDRIAL":
		return "MT"
	}
	if n, err := strconv.Atoi(c); err == nil {
		return strconv.Itoa(n)
	}
	return c
}

func isHeaderRow(first string) bool {
	switch strings.ToLower(strings.Trim(strings.TrimSpace(first), `"`)) {
	case "rsid", "rs id", "rs#", "snp", "snp id":
		return true
	}
	return false
}

func splitFields(line string, delim byte) []string {
	var parts []string
	if delim == 0 {
		parts = strings.Fields(line)
	} else {
		parts = strings.Split(line, string(delim))
	}
	for i, p := range parts {
		parts[i] = strings.Trim(strings.TrimSpace(p), `"`)
	}
	return parts
}

// Parse reads a raw data file and normalizes it. The format, delimiter and
// column layout are detected from the content.
func Parse(r io.Reader) (*Genome, *Report, error) {
	sc := bufio.NewScanner(r)
	sc.Buffer(make([]byte, 0, 64*1024), 4*1024*1024)

	rep := &Report{}
	var comments []string
	var delim byte = '\t'
	layoutKnown, split := false, false
	delimKnown := false
	seen := make(map[string]struct{}, 700_000)
	var calls []Call

	lineNo := 0
	for sc.Scan() {
		lineNo++
		line := strings.TrimRight(sc.Text(), "\r\n")
		line = strings.TrimPrefix(line, "\ufeff") // BOM
		trimmed := strings.TrimSpace(line)
		if trimmed == "" {
			continue
		}
		if strings.HasPrefix(trimmed, "#") {
			if len(comments) < 500 {
				comments = append(comments, trimmed)
			}
			continue
		}
		if !delimKnown {
			switch {
			case strings.Contains(line, "\t"):
				delim = '\t'
			case strings.Contains(line, ","):
				delim = ','
			default:
				delim = 0
			}
			delimKnown = true
		}
		fields := splitFields(line, delim)

		if !layoutKnown {
			if isHeaderRow(fields[0]) {
				split = len(fields) >= 5
				for _, f := range fields {
					if strings.EqualFold(f, "allele1") {
						split = true
					}
				}
				layoutKnown = true
				continue
			}
			switch {
			case len(fields) >= 5:
				split = true
			case len(fields) == 4:
				split = false
			default:
				return nil, rep, fmt.Errorf("line %d: unrecognized layout: want 4 columns (rsid, chromosome, position, genotype) or 5 (rsid, chromosome, position, allele1, allele2), got %d", lineNo, len(fields))
			}
			layoutKnown = true
		} else if isHeaderRow(fields[0]) {
			continue
		}

		rep.Rows++
		want := 4
		if split {
			want = 5
		}
		if len(fields) < want {
			rep.Malformed++
			rep.warnf("line %d: want %d columns, got %d", lineNo, want, len(fields))
			continue
		}
		rsid := strings.ToLower(fields[0])
		if rsid == "" {
			rep.Malformed++
			rep.warnf("line %d: empty rsid", lineNo)
			continue
		}
		pos, err := strconv.Atoi(fields[2])
		if err != nil || pos < 0 {
			rep.Malformed++
			rep.warnf("line %d: bad position %q", lineNo, fields[2])
			continue
		}

		var a1, a2 byte
		var invalid bool
		if split {
			x, y := fields[3], fields[4]
			switch {
			case x == "" || y == "":
				rep.Malformed++
				rep.warnf("line %d: want both alleles", lineNo)
				continue
			case x == "0" || y == "0":
				a1, a2 = '-', '-'
			default:
				a1, a2, invalid = NormalizeAlleles(x, y)
			}
		} else {
			g := fields[3]
			switch {
			case len(g) == 2:
				a1, a2, invalid = NormalizeAlleles(g[:1], g[1:])
			case len(g) == 1:
				a1, a2, invalid = NormalizeAlleles(g, "")
			case g == "":
				a1, a2 = '-', '-'
			default:
				a1, a2, invalid = '-', '-', true
			}
		}
		if invalid {
			rep.InvalidAlleles++
		}

		if _, dup := seen[rsid]; dup {
			rep.Duplicates++
			continue
		}
		seen[rsid] = struct{}{}

		c := Call{RSID: rsid, Chrom: normalizeChrom(fields[1]), Pos: pos, A1: a1, A2: a2}
		if c.NoCall() {
			rep.NoCalls++
		}
		if a1 == 'D' || a1 == 'I' || a2 == 'D' || a2 == 'I' {
			rep.Indels++
		}
		if !strings.HasPrefix(rsid, "rs") {
			rep.NonRS++
		}
		calls = append(calls, c)
	}
	if err := sc.Err(); err != nil {
		return nil, rep, fmt.Errorf("reading file: %w", err)
	}

	rep.Imported = len(calls)
	if rep.Imported == 0 {
		return nil, rep, errors.New("no genotype rows found: this does not look like a 23andMe, AncestryDNA or MyHeritage raw data file")
	}
	if float64(rep.Malformed) > maxMalformedRatio*float64(rep.Rows) {
		return nil, rep, fmt.Errorf("%d of %d rows could not be read (first problem: %s); the file may be cut off or corrupt", rep.Malformed, rep.Rows, firstOr(rep.Warnings))
	}

	build, warn := detectBuild(comments)
	rep.Build = build
	if warn != "" {
		rep.warnf("%s", warn)
	}
	rep.Format = detectBrand(comments)
	if rep.Format == FormatUnknown {
		switch {
		case split && delim == '\t':
			rep.Format = FormatAncestry
		case delim == ',':
			rep.Format = FormatMyHeritage
		default:
			rep.Format = Format23andMe
		}
	}

	g := &Genome{Meta: Meta{Format: rep.Format, Build: build}, Calls: calls}
	g.Sort()
	return g, rep, nil
}

func firstOr(w []string) string {
	if len(w) == 0 {
		return "unknown"
	}
	return w[0]
}

// ParseFile opens a raw data file, which may be plain text, gzip or a zip
// archive as downloaded from the vendor, and parses it.
func ParseFile(path string) (*Genome, *Report, error) {
	rc, err := OpenRaw(path)
	if err != nil {
		return nil, nil, err
	}
	defer func() { _ = rc.Close() }()
	g, rep, err := Parse(rc)
	if err != nil {
		return nil, rep, err
	}
	g.Meta.Source = filepath.Base(path)
	g.Meta.ImportedAt = time.Now().UTC().Format(time.RFC3339)
	return g, rep, nil
}

type multiCloser struct {
	io.Reader
	closers []io.Closer
}

func (m *multiCloser) Close() error {
	var first error
	for _, c := range m.closers {
		if err := c.Close(); err != nil && first == nil {
			first = err
		}
	}
	return first
}

// OpenRaw opens path and unwraps zip or gzip compression, detected from the
// file's first bytes and not from its name.
func OpenRaw(path string) (io.ReadCloser, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	var magic [4]byte
	n, _ := io.ReadFull(f, magic[:])
	if _, err := f.Seek(0, io.SeekStart); err != nil {
		_ = f.Close()
		return nil, err
	}
	switch {
	case n >= 4 && magic[0] == 'P' && magic[1] == 'K' && magic[2] == 3 && magic[3] == 4:
		_ = f.Close()
		zr, err := zip.OpenReader(path)
		if err != nil {
			return nil, fmt.Errorf("opening zip: %w", err)
		}
		entry := pickZipEntry(zr.File)
		if entry == nil {
			_ = zr.Close()
			return nil, errors.New("zip archive has no .txt or .csv file")
		}
		rc, err := entry.Open()
		if err != nil {
			_ = zr.Close()
			return nil, err
		}
		return &multiCloser{Reader: rc, closers: []io.Closer{rc, zr}}, nil
	case n >= 2 && magic[0] == 0x1f && magic[1] == 0x8b:
		gz, err := gzip.NewReader(f)
		if err != nil {
			_ = f.Close()
			return nil, err
		}
		return &multiCloser{Reader: gz, closers: []io.Closer{gz, f}}, nil
	}
	return f, nil
}

// pickZipEntry chooses the data file in a vendor zip: the largest .txt, .csv
// or .tsv entry, ignoring macOS resource forks.
func pickZipEntry(files []*zip.File) *zip.File {
	var best *zip.File
	for _, zf := range files {
		if zf.FileInfo().IsDir() || strings.HasPrefix(zf.Name, "__MACOSX/") || strings.HasPrefix(filepath.Base(zf.Name), ".") {
			continue
		}
		switch strings.ToLower(filepath.Ext(zf.Name)) {
		case ".txt", ".csv", ".tsv":
		default:
			continue
		}
		if best == nil || zf.UncompressedSize64 > best.UncompressedSize64 {
			best = zf
		}
	}
	return best
}

// TSVOptions controls WriteTSV.
type TSVOptions struct {
	// DropMT leaves out mitochondrial calls. 23andMe numbers MT positions on
	// hg19's chrM, not the rCRS, so they need a separate liftover before use.
	DropMT bool
	// Header writes a comment line naming the columns.
	Header bool
}

// WriteTSV writes the genome as tab-separated rsid, chromosome, position and
// two-letter genotype, sorted by chromosome and position, with "--" for a
// no-call. This is the layout bcftools convert --tsv2vcf reads, and the
// layout of a 23andMe file.
func WriteTSV(w io.Writer, g *Genome, opt TSVOptions) error {
	bw := bufio.NewWriter(w)
	if opt.Header {
		fmt.Fprintln(bw, "# rsid\tchromosome\tposition\tgenotype")
	}
	for _, c := range g.ByPosition() {
		if opt.DropMT && c.Chrom == "MT" {
			continue
		}
		if _, err := fmt.Fprintf(bw, "%s\t%s\t%d\t%s\n", c.RSID, c.Chrom, c.Pos, c.Raw()); err != nil {
			return err
		}
	}
	return bw.Flush()
}

// ChromCounts returns the number of calls per chromosome, in genome order.
func (g *Genome) ChromCounts() []ChromCount {
	m := map[string]int{}
	for _, c := range g.Calls {
		m[c.Chrom]++
	}
	out := make([]ChromCount, 0, len(m))
	for k, v := range m {
		out = append(out, ChromCount{Chrom: k, Count: v})
	}
	sort.Slice(out, func(i, j int) bool { return chromOrder(out[i].Chrom) < chromOrder(out[j].Chrom) })
	return out
}

// ChromCount is a chromosome and its number of calls.
type ChromCount struct {
	Chrom string `json:"chromosome"`
	Count int    `json:"count"`
}
