// Package gwas reads the GWAS Catalog (NHGRI-EBI): associations between
// single-nucleotide variants and traits found in genome-wide association
// studies.
//
// The catalog is open data; see https://www.ebi.ac.uk/gwas/docs/about. The
// file read here is "All associations v1.0.2" with ontology annotations, as
// published on the GWAS Catalog FTP site.
package gwas

import (
	"archive/zip"
	"bufio"
	"errors"
	"fmt"
	"io"
	"math"
	"regexp"
	"strconv"
	"strings"
)

// MaxP is the p-value an association must beat to be kept: the conventional
// threshold for genome-wide significance. Weaker associations are numerous
// and mostly do not replicate.
const MaxP = 5e-8

// minMLogP is -log10(MaxP). Significance is decided on this scale because the
// strongest associations have p-values such as 1E-500, which no float64 holds.
var minMLogP = -math.Log10(MaxP)

// Association is one reported association between a variant, a risk allele and
// a trait. The same association is often reported by several studies; the
// store merges them and reports the strongest, with the number of studies.
type Association struct {
	RSID      string  // lowercase
	Gene      string  // mapped gene(s), as the catalog gives them
	Trait     string  // the catalog's mapped trait, or the reported trait if it has none
	Allele    string  // the risk allele as reported: A, C, G or T, usually but not always on the plus strand
	PValue    string  // as reported, for example "4E-6" or "1E-500"
	MLogP     float64 // -log10 of the p-value
	Effect    string  // odds ratio or beta with its confidence interval, as reported
	RiskAF    float64
	HasRiskAF bool
	PubMed    string
	Author    string // first author
	Journal   string
	Date      string // publication date, YYYY-MM-DD
	Study     string // title of the study
	Accession string // GCST accession of the study
	Studies   int    // studies that report this association; set by the store
}

// Release describes a parsed download.
type Release struct {
	Created string // date of the file, for example "2026-11-18"; may be empty
	Rows    int    // rows read
	Kept    int    // rows passed to the callback
	Skipped int    // rows left out: no single rsID and risk allele, or not genome-wide significant
}

var (
	reRisk   = regexp.MustCompile(`^rs\d+-[ACGT]$`)
	reDate   = regexp.MustCompile(`^\d{4}-\d{2}-\d{2}`)
	required = []string{
		"PUBMEDID", "FIRST AUTHOR", "DATE", "JOURNAL", "STUDY", "DISEASE/TRAIT", "MAPPED_GENE", "REPORTED GENE(S)",
		"STRONGEST SNP-RISK ALLELE", "SNPS", "RISK ALLELE FREQUENCY", "P-VALUE", "PVALUE_MLOG", "OR or BETA",
		"95% CI (TEXT)", "MAPPED_TRAIT", "STUDY ACCESSION",
	}
)

// ReadZip parses gwas-catalog-associations_ontology-annotated-full.zip as
// downloaded from the GWAS Catalog. See Parse for each.
func ReadZip(r io.ReaderAt, size int64, each func(*Association) error) (*Release, error) {
	zr, err := zip.NewReader(r, size)
	if err != nil {
		return nil, fmt.Errorf("gwas: not a zip archive: %w", err)
	}
	for _, f := range zr.File {
		if !strings.HasSuffix(strings.ToLower(f.Name), ".tsv") || f.FileInfo().IsDir() {
			continue
		}
		rc, err := f.Open()
		if err != nil {
			return nil, err
		}
		defer func() { _ = rc.Close() }()
		rel, err := Parse(rc, each)
		if err != nil {
			return nil, err
		}
		rel.Created = f.Modified.Format("2006-01-02")
		return rel, nil
	}
	return nil, errors.New("gwas: the archive has no .tsv file; is this the GWAS Catalog associations download?")
}

// Parse reads the tab-separated associations file and calls each with every
// row that names one rsID and risk allele and is genome-wide significant. The
// catalog has over a million rows, so nothing is collected here. The pointer
// is only valid during the call. An error from each stops the read. The file
// is not quoted, so lines are split on tabs without CSV rules.
func Parse(r io.Reader, each func(*Association) error) (*Release, error) {
	sc := bufio.NewScanner(r)
	sc.Buffer(make([]byte, 1<<20), 16<<20)
	if !sc.Scan() {
		if err := sc.Err(); err != nil {
			return nil, fmt.Errorf("gwas: reading header: %w", err)
		}
		return nil, errors.New("gwas: the file is empty")
	}
	cols := map[string]int{}
	for i, h := range strings.Split(strings.TrimSuffix(sc.Text(), "\r"), "\t") {
		cols[strings.TrimSpace(strings.TrimPrefix(h, "\ufeff"))] = i
	}
	for _, c := range required {
		if _, ok := cols[c]; !ok {
			return nil, fmt.Errorf("gwas: missing column %q; is this the GWAS Catalog associations download?", c)
		}
	}
	rel := &Release{}
	for sc.Scan() {
		rel.Rows++
		f := strings.Split(strings.TrimSuffix(sc.Text(), "\r"), "\t")
		a, ok := association(func(name string) string {
			if i := cols[name]; i < len(f) {
				return strings.TrimSpace(f[i])
			}
			return ""
		})
		if !ok {
			rel.Skipped++
			continue
		}
		rel.Kept++
		if err := each(&a); err != nil {
			return nil, err
		}
	}
	if err := sc.Err(); err != nil {
		return nil, fmt.Errorf("gwas: %w", err)
	}
	if rel.Kept == 0 {
		return nil, errors.New("gwas: no genome-wide significant single-variant associations found")
	}
	return rel, nil
}

// association converts one row. It reports false for rows that do not name a
// single rsID with a known risk allele, or that are not genome-wide
// significant.
func association(get func(string) string) (Association, bool) {
	// "rs123-A": the strongest SNP and its risk allele. "?" and haplotypes such
	// as "rs1-A; rs2-G" do not match.
	raw := get("STRONGEST SNP-RISK ALLELE")
	i := strings.LastIndexByte(raw, '-')
	if i < 0 {
		return Association{}, false
	}
	rsid, allele := strings.ToLower(raw[:i]), strings.ToUpper(raw[i+1:])
	if !reRisk.MatchString(rsid+"-"+allele) || !strings.EqualFold(get("SNPS"), rsid) {
		return Association{}, false
	}
	mlog, ok := mlogP(get("P-VALUE"), get("PVALUE_MLOG"))
	if !ok || mlog <= minMLogP+1e-9 { // the tolerance keeps exactly 5E-8 out despite rounding
		return Association{}, false
	}
	trait := get("MAPPED_TRAIT")
	if trait == "" {
		trait = get("DISEASE/TRAIT")
	}
	if trait == "" {
		return Association{}, false
	}
	gene := get("MAPPED_GENE")
	if gene == "" || gene == "NR" {
		gene = get("REPORTED GENE(S)")
	}
	if gene == "NR" {
		gene = ""
	}
	a := Association{
		RSID:      rsid,
		Gene:      gene,
		Trait:     trait,
		Allele:    allele,
		PValue:    get("P-VALUE"),
		MLogP:     mlog,
		Effect:    strings.TrimSpace(get("OR or BETA") + " " + get("95% CI (TEXT)")),
		PubMed:    get("PUBMEDID"),
		Author:    get("FIRST AUTHOR"),
		Journal:   get("JOURNAL"),
		Study:     get("STUDY"),
		Accession: get("STUDY ACCESSION"),
	}
	if d := get("DATE"); reDate.MatchString(d) {
		a.Date = d[:10]
	}
	if af, err := strconv.ParseFloat(get("RISK ALLELE FREQUENCY"), 64); err == nil && af >= 0 && af <= 1 {
		a.RiskAF, a.HasRiskAF = af, true
	}
	return a, true
}

// mlogP returns -log10 of a p-value. It reads the p-value text, such as
// "4E-12" or "1E-500", as mantissa and exponent, so values below the float64
// range work. If the text cannot be read it uses the catalog's PVALUE_MLOG
// column. It reports false if neither gives a p-value between 0 and 1.
func mlogP(text, mlogText string) (float64, bool) {
	mant, exp := strings.ToUpper(strings.TrimSpace(text)), "0"
	if i := strings.IndexByte(mant, 'E'); i >= 0 {
		mant, exp = mant[:i], mant[i+1:]
	}
	m, err1 := strconv.ParseFloat(mant, 64)
	e, err2 := strconv.Atoi(exp)
	if err1 == nil && err2 == nil && m > 0 {
		v := -(math.Log10(m) + float64(e))
		if v >= 0 && !math.IsNaN(v) && !math.IsInf(v, 0) {
			return v, true
		}
		return 0, false
	}
	if v, err := strconv.ParseFloat(mlogText, 64); err == nil && v >= 0 && !math.IsNaN(v) && !math.IsInf(v, 0) {
		return v, true
	}
	return 0, false
}
