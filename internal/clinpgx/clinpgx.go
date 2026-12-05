// Package clinpgx reads ClinPGx (formerly PharmGKB) clinical annotations:
// curated statements about how a genotype affects a person's response to a
// drug.
//
// ClinPGx data is licensed under CC BY-SA 4.0 and may not be sold:
// https://www.clinpgx.org/page/dataUsagePolicy
package clinpgx

import (
	"archive/zip"
	"bufio"
	"encoding/csv"
	"errors"
	"fmt"
	"io"
	"path"
	"regexp"
	"sort"
	"strings"
)

// Genotype is the annotation text for one genotype, for example "CT".
type Genotype struct {
	Genotype string
	Text     string
	Function string // allele function, when ClinPGx gives one
}

// Annotation is a clinical annotation of a single rsID. Genotypes are on the
// plus strand of the chromosome.
type Annotation struct {
	ID         string
	RSID       string // lowercase
	Gene       string
	Level      string   // level of evidence: 1A, 1B, 2A, 2B, 3 or 4
	Categories []string // Efficacy, Toxicity, Dosage, Metabolism/PK, PD, Other
	Drugs      []string
	Phenotypes []string
	URL        string
	Genotypes  []Genotype
}

// Levels lists the levels of evidence, strongest first.
var Levels = []string{"1A", "1B", "2A", "2B", "3", "4"}

// Release describes a parsed download.
type Release struct {
	Created     string // date the files were created, for example "2025-07-05"
	Annotations []Annotation
	Skipped     int // annotations of haplotypes such as CYP2D6*4, which a chip cannot call
}

const (
	annotationsFile = "clinical_annotations.tsv"
	allelesFile     = "clinical_ann_alleles.tsv"
)

var (
	reRSID    = regexp.MustCompile(`^rs\d+$`)
	reCreated = regexp.MustCompile(`^CREATED_(\d{4}-\d{2}-\d{2})\.txt$`)
)

// ReadZip parses clinicalAnnotations.zip as downloaded from ClinPGx.
func ReadZip(r io.ReaderAt, size int64) (*Release, error) {
	zr, err := zip.NewReader(r, size)
	if err != nil {
		return nil, fmt.Errorf("clinpgx: not a zip archive: %w", err)
	}
	files := map[string]*zip.File{}
	rel := &Release{}
	for _, f := range zr.File {
		name := path.Base(f.Name)
		files[name] = f
		if m := reCreated.FindStringSubmatch(name); m != nil {
			rel.Created = m[1]
		}
	}
	open := func(name string) (io.ReadCloser, error) {
		f := files[name]
		if f == nil {
			return nil, fmt.Errorf("clinpgx: archive has no %s; is this clinicalAnnotations.zip?", name)
		}
		return f.Open()
	}
	ann, err := open(annotationsFile)
	if err != nil {
		return nil, err
	}
	defer func() { _ = ann.Close() }()
	alleles, err := open(allelesFile)
	if err != nil {
		return nil, err
	}
	defer func() { _ = alleles.Close() }()
	if err := parse(rel, ann, alleles); err != nil {
		return nil, err
	}
	return rel, nil
}

// tsv reads a tab-separated file with a header row and calls fn with each row
// as a map from column name to value.
func tsv(r io.Reader, name string, required []string, fn func(map[string]string)) error {
	cr := csv.NewReader(bufio.NewReaderSize(r, 1<<20))
	cr.Comma = '\t'
	cr.LazyQuotes = true
	cr.FieldsPerRecord = -1
	header, err := cr.Read()
	if err != nil {
		return fmt.Errorf("clinpgx: %s: reading header: %w", name, err)
	}
	cols := map[string]int{}
	for i, h := range header {
		cols[strings.TrimSpace(h)] = i
	}
	for _, c := range required {
		if _, ok := cols[c]; !ok {
			return fmt.Errorf("clinpgx: %s: missing column %q", name, c)
		}
	}
	row := make(map[string]string, len(cols))
	for {
		rec, err := cr.Read()
		if errors.Is(err, io.EOF) {
			return nil
		}
		if err != nil {
			return fmt.Errorf("clinpgx: %s: %w", name, err)
		}
		for c, i := range cols {
			if i < len(rec) {
				row[c] = strings.TrimSpace(rec[i])
			} else {
				row[c] = ""
			}
		}
		fn(row)
	}
}

func list(s string) []string {
	var out []string
	for _, p := range strings.Split(s, ";") {
		if p = strings.TrimSpace(p); p != "" {
			out = append(out, p)
		}
	}
	return out
}

func parse(rel *Release, annotations, alleles io.Reader) error {
	byID := map[string]*Annotation{}
	var order []string
	err := tsv(annotations, annotationsFile,
		[]string{"Clinical Annotation ID", "Variant/Haplotypes", "Gene", "Level of Evidence", "Phenotype Category", "Drug(s)", "Phenotype(s)", "URL"},
		func(row map[string]string) {
			variant := strings.ToLower(row["Variant/Haplotypes"])
			if !reRSID.MatchString(variant) {
				rel.Skipped++
				return
			}
			a := &Annotation{
				ID:         row["Clinical Annotation ID"],
				RSID:       variant,
				Gene:       row["Gene"],
				Level:      row["Level of Evidence"],
				Categories: list(row["Phenotype Category"]),
				Drugs:      list(row["Drug(s)"]),
				Phenotypes: list(row["Phenotype(s)"]),
				URL:        row["URL"],
			}
			if a.ID == "" {
				return
			}
			byID[a.ID] = a
			order = append(order, a.ID)
		})
	if err != nil {
		return err
	}
	err = tsv(alleles, allelesFile, []string{"Clinical Annotation ID", "Genotype/Allele", "Annotation Text"},
		func(row map[string]string) {
			a := byID[row["Clinical Annotation ID"]]
			if a == nil || row["Genotype/Allele"] == "" {
				return
			}
			a.Genotypes = append(a.Genotypes, Genotype{
				Genotype: row["Genotype/Allele"],
				Text:     row["Annotation Text"],
				Function: row["Allele Function"],
			})
		})
	if err != nil {
		return err
	}
	for _, id := range order {
		a := byID[id]
		if len(a.Genotypes) > 0 {
			rel.Annotations = append(rel.Annotations, *a)
		}
	}
	if len(rel.Annotations) == 0 {
		return errors.New("clinpgx: no rsID annotations with genotypes found")
	}
	return nil
}

// Canonical turns a ClinPGx genotype into the sorted two-letter form used
// to compare it with a chip call: "TC" becomes "CT", and a single allele "A",
// written for a hemizygous call, becomes "AA". It reports false for anything
// else, such as deletions or repeat alleles, which a chip cannot call.
func Canonical(g string) (string, bool) {
	g = strings.ToUpper(strings.ReplaceAll(strings.TrimSpace(g), "/", ""))
	switch len(g) {
	case 1:
		g += g
	case 2:
	default:
		return "", false
	}
	if !strings.ContainsRune("ACGT", rune(g[0])) || !strings.ContainsRune("ACGT", rune(g[1])) {
		return "", false
	}
	b := []byte(g)
	sort.Slice(b, func(i, j int) bool { return b[i] < b[j] })
	return string(b), true
}

// LevelRank orders levels of evidence: 0 for 1A, the strongest, up to 5 for
// 4. An unknown level ranks last.
func LevelRank(level string) int {
	for i, l := range Levels {
		if l == level {
			return i
		}
	}
	return len(Levels)
}
