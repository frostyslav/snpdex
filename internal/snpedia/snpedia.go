// Package snpedia reads genotype ratings from a SNPedia cache.
//
// SNPedia is a community-written wiki of human genetic variants. Its pages for
// a genotype, such as Rs1801133(C;T), carry a magnitude (how much it matters,
// 0 to about 10), a repute (Good or Bad) and a one-line summary. The cache is a
// SQLite file whose pages table holds the wiki markup of each page.
//
// The cache also holds many genotype pages that a bot wrote from ClinVar.
// snpdex reads ClinVar itself, so those pages and pages that rate a genotype
// with magnitude 0 are left out; see keep.
//
// SNPedia alleles are on the strand its Orientation field names. The reader
// returns that orientation with each genotype, and the analysis decides how to
// use it.
//
// SNPedia content is licensed CC BY-NC-SA 3.0.
package snpedia

import (
	"database/sql"
	"errors"
	"fmt"
	"net/url"
	"regexp"
	"strconv"
	"strings"
	"unicode/utf8"

	_ "modernc.org/sqlite" // registers the "sqlite" driver
)

// Strand orientations of a SNPedia site, as the Orientation field gives them.
const (
	OrientationPlus  = "plus"
	OrientationMinus = "minus"
)

// MaxSummary is the longest summary kept, in bytes.
const MaxSummary = 400

// Genotype is SNPedia's rating of one genotype at one SNV.
type Genotype struct {
	RSID string // lowercase, for example "rs1801133"
	// A1 and A2 are the genotype's alleles as SNPedia writes them, sorted.
	A1, A2 string
	// Magnitude is SNPedia's measure of importance. It is greater than 0 for
	// every genotype returned.
	Magnitude float64
	// Repute is "Good", "Bad" or "" when SNPedia gives none.
	Repute  string
	Summary string // plain text
	Gene    string
	// Orientation is the strand of A1 and A2 relative to the plus strand of the
	// reference genome: "plus", "minus" or "" when SNPedia does not say.
	Orientation string
}

// Release describes the cache that was read.
type Release struct {
	Version string // date of the scrape, YYYY-MM-DD
}

var titleRE = regexp.MustCompile(`^[Rr]s(\d+)\(([ACGT]);([ACGT])\)$`)

// ReadDB reads the SQLite cache at path and calls fn for every genotype that
// snpdex keeps. It stops at the first error from fn.
func ReadDB(path string, fn func(*Genotype) error) (Release, error) {
	u := url.URL{Scheme: "file", Path: path, RawQuery: "mode=ro"}
	db, err := sql.Open("sqlite", u.String())
	if err != nil {
		return Release{}, err
	}
	defer func() { _ = db.Close() }()

	sites, err := readSites(db)
	if err != nil {
		return Release{}, err
	}
	var rel Release
	var scraped sql.NullString
	if err := db.QueryRow("SELECT MAX(scraped_at) FROM pages").Scan(&scraped); err != nil {
		return rel, fmt.Errorf("reading the SNPedia cache: %w", err)
	}
	if len(scraped.String) >= 10 {
		rel.Version = scraped.String[:10]
	}

	rows, err := db.Query("SELECT title, content FROM pages WHERE category = 'genotype'")
	if err != nil {
		return rel, fmt.Errorf("reading the SNPedia cache: %w", err)
	}
	defer func() { _ = rows.Close() }()
	for rows.Next() {
		var title, content string
		if err := rows.Scan(&title, &content); err != nil {
			return rel, err
		}
		g, ok := parseGenotype(title, content)
		if !ok {
			continue
		}
		site := sites[g.RSID]
		g.Gene, g.Orientation = site.gene, site.orientation
		if err := fn(&g); err != nil {
			return rel, err
		}
	}
	return rel, rows.Err()
}

type site struct{ gene, orientation string }

// readSites reads the gene and orientation of every SNP page.
func readSites(db *sql.DB) (map[string]site, error) {
	rows, err := db.Query("SELECT title, content FROM pages WHERE category = 'snp'")
	if err != nil {
		return nil, fmt.Errorf("reading the SNPedia cache (is this a SNPedia cache?): %w", err)
	}
	defer func() { _ = rows.Close() }()
	out := map[string]site{}
	for rows.Next() {
		var title, content string
		if err := rows.Scan(&title, &content); err != nil {
			return nil, err
		}
		body, _, ok := template(content, "Rsnum")
		if !ok {
			continue
		}
		p := params(body)
		s := site{gene: p["gene"]}
		if s.gene == "" {
			s.gene = p["gene_s"]
		}
		switch strings.ToLower(p["orientation"]) {
		case OrientationPlus:
			s.orientation = OrientationPlus
		case OrientationMinus:
			s.orientation = OrientationMinus
		}
		out[strings.ToLower(title)] = s
	}
	return out, rows.Err()
}

// parseGenotype reads one genotype page. ok is false for a page snpdex does
// not keep: not a single-base genotype, no usable rating, or one derived from
// ClinVar.
func parseGenotype(title, content string) (Genotype, bool) {
	m := titleRE.FindStringSubmatch(title)
	if m == nil {
		return Genotype{}, false
	}
	body, _, ok := template(content, "Genotype")
	if !ok || fromClinVar(content) {
		return Genotype{}, false
	}
	p := params(body)
	mag, err := strconv.ParseFloat(p["magnitude"], 64)
	if err != nil || mag <= 0 {
		return Genotype{}, false
	}
	a1, a2 := m[2], m[3]
	if a1 > a2 {
		a1, a2 = a2, a1
	}
	g := Genotype{
		RSID:      "rs" + m[1],
		A1:        a1,
		A2:        a2,
		Magnitude: mag,
		Summary:   truncate(plainText(p["summary"]), MaxSummary),
	}
	switch strings.ToLower(p["repute"]) {
	case "good":
		g.Repute = "Good"
	case "bad":
		g.Repute = "Bad"
	}
	return g, true
}

// fromClinVar reports whether a page names ClinVar or ClinGen. A bot wrote
// those pages from ClinVar, and the hand-written ones that mention it are
// left out too, because snpdex already shows ClinVar.
func fromClinVar(content string) bool {
	l := strings.ToLower(content)
	return strings.Contains(l, "clinvar") || strings.Contains(l, "clingen")
}

// template returns the body of the first {{name ...}} template in s, which is
// the text between the name and the closing braces, and the index just after
// the closing braces. The name is matched without regard to case.
func template(s, name string) (body string, end int, ok bool) {
	lower := strings.ToLower(s)
	open := "{{" + strings.ToLower(name)
	from := 0
	for {
		i := strings.Index(lower[from:], open)
		if i < 0 {
			return "", 0, false
		}
		i += from
		j := i + len(open)
		// The name must end here: "{{Genotype" but not "{{Genotypes".
		if j < len(s) && (s[j] == '|' || s[j] == '\n' || s[j] == ' ' || s[j] == '}' || s[j] == '\r') {
			if e := closing(s, i); e > 0 {
				return s[j : e-2], e, true
			}
			return "", 0, false
		}
		from = j
	}
}

// closing returns the index just after the "}}" that closes the "{{" at
// s[i:], or -1.
func closing(s string, i int) int {
	depth := 0
	for k := i; k+1 < len(s); k++ {
		switch {
		case s[k] == '{' && s[k+1] == '{':
			depth++
			k++
		case s[k] == '}' && s[k+1] == '}':
			depth--
			k++
			if depth == 0 {
				return k + 1
			}
		}
	}
	return -1
}

// params splits a template body into its named parameters. Keys are
// lowercase and values are trimmed. A "|" inside [[...]] or a nested {{...}}
// does not start a new parameter.
func params(body string) map[string]string {
	out := map[string]string{}
	depth, start := 0, 0
	flush := func(end int) {
		part := body[start:end]
		if k, v, ok := strings.Cut(part, "="); ok {
			out[strings.ToLower(strings.TrimSpace(k))] = strings.TrimSpace(v)
		}
	}
	for i := 0; i < len(body); i++ {
		two := ""
		if i+1 < len(body) {
			two = body[i : i+2]
		}
		switch {
		case two == "{{" || two == "[[":
			depth++
			i++
		case two == "}}" || two == "]]":
			depth--
			i++
		case body[i] == '|' && depth == 0:
			flush(i)
			start = i + 1
		}
	}
	flush(len(body))
	return out
}

var (
	linkRE     = regexp.MustCompile(`\[\[(?:[^\]|]*\|)?([^\]]*)\]\]`)
	extLinkRE  = regexp.MustCompile(`\[https?://[^\s\]]+(?:\s+([^\]]*))?\]`)
	tagRE      = regexp.MustCompile(`<[^>]*>`)
	quotesRE   = regexp.MustCompile(`'{2,}`)
	spaceRE    = regexp.MustCompile(`\s+`)
	templateRE = regexp.MustCompile(`\{\{[^{}]*\}\}`)
)

// plainText turns wiki markup into plain text: templates are dropped, links
// are replaced by their label, and quote marks and tags are removed.
func plainText(s string) string {
	for { // innermost templates first
		t := templateRE.ReplaceAllString(s, "")
		if t == s {
			break
		}
		s = t
	}
	s = linkRE.ReplaceAllString(s, "$1")
	s = extLinkRE.ReplaceAllString(s, "$1")
	s = tagRE.ReplaceAllString(s, "")
	s = quotesRE.ReplaceAllString(s, "")
	return strings.TrimSpace(spaceRE.ReplaceAllString(s, " "))
}

// truncate shortens s to at most n bytes, at a word boundary, adding "…".
func truncate(s string, n int) string {
	if len(s) <= n {
		return s
	}
	cut := s[:n]
	if i := strings.LastIndexByte(cut, ' '); i > n/2 {
		cut = cut[:i]
	}
	for !utf8.ValidString(cut) { // do not cut a multi-byte character in half
		cut = cut[:len(cut)-1]
	}
	return strings.TrimRight(cut, " ,;:") + "…"
}

// ErrNoGenotypes reports a cache without a single usable genotype.
var ErrNoGenotypes = errors.New("the SNPedia cache has no usable genotype ratings")
