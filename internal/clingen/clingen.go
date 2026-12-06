// Package clingen reads ClinGen's gene-disease validity curations.
//
// ClinGen data is released under CC0, with attribution requested:
// https://clinicalgenome.org/docs/terms-of-use/
package clingen

import (
	"encoding/csv"
	"errors"
	"fmt"
	"io"
	"strings"

	"github.com/frostyslav/snpdex/internal/medgen"
)

// Curation is ClinGen's verdict on whether a gene causes a disease.
type Curation struct {
	Gene           string // HGNC symbol
	Disease        string
	MondoID        string // for example "MONDO:0013212"
	MOI            string // inheritance mode code from the medgen package, or "" when not stated
	Classification string // Definitive, Strong, Moderate, Limited, Disputed, Refuted, ...
	URL            string
	Date           string // classification date, YYYY-MM-DD
}

// moi maps ClinGen's mode of inheritance to the shared mode codes. Other
// values (semidominant, unknown, not reported) are left out.
var moi = map[string]string{
	"AD": medgen.AutosomalDominant,
	"AR": medgen.AutosomalRecessive,
	"XL": medgen.XLinked,
	"MT": medgen.Mitochondrial,
}

// Parse reads the "Gene-Disease Validity" CSV download. The file starts with a
// few banner lines and separator rows before the header, which are skipped.
func Parse(r io.Reader) ([]Curation, error) {
	cr := csv.NewReader(r)
	cr.FieldsPerRecord = -1
	cr.LazyQuotes = true
	var cols map[string]int
	var out []Curation
	for {
		rec, err := cr.Read()
		if errors.Is(err, io.EOF) {
			break
		}
		if err != nil {
			return nil, fmt.Errorf("clingen: %w", err)
		}
		if cols == nil {
			if len(rec) > 0 && strings.TrimPrefix(rec[0], "\ufeff") == "GENE SYMBOL" {
				cols = map[string]int{}
				for i, h := range rec {
					cols[strings.TrimSpace(strings.TrimPrefix(h, "\ufeff"))] = i
				}
				for _, c := range []string{"DISEASE LABEL", "DISEASE ID (MONDO)", "MOI", "CLASSIFICATION"} {
					if _, ok := cols[c]; !ok {
						return nil, fmt.Errorf("clingen: missing column %q; is this the ClinGen gene-disease validity download?", c)
					}
				}
			}
			continue
		}
		get := func(name string) string {
			if i, ok := cols[name]; ok && i < len(rec) {
				return strings.TrimSpace(rec[i])
			}
			return ""
		}
		gene, mondo := get("GENE SYMBOL"), get("DISEASE ID (MONDO)")
		if gene == "" || !strings.HasPrefix(mondo, "MONDO:") {
			continue // separator rows and curations without a MONDO disease
		}
		date := get("CLASSIFICATION DATE")
		if len(date) >= 10 {
			date = date[:10]
		}
		out = append(out, Curation{
			Gene:           gene,
			Disease:        get("DISEASE LABEL"),
			MondoID:        mondo,
			MOI:            moi[strings.ToUpper(get("MOI"))],
			Classification: get("CLASSIFICATION"),
			URL:            get("ONLINE REPORT"),
			Date:           date,
		})
	}
	if cols == nil {
		return nil, errors.New("clingen: no header row; is this the ClinGen gene-disease validity download?")
	}
	if len(out) == 0 {
		return nil, errors.New("clingen: no curations found")
	}
	return out, nil
}

// Created returns the file's creation date from its "FILE CREATED: 2026-12-06"
// banner line, or "" if there is none.
func Created(data []byte) string {
	head := string(data[:min(len(data), 2048)])
	_, rest, ok := strings.Cut(head, "FILE CREATED:")
	if !ok {
		return ""
	}
	rest = strings.TrimSpace(rest)
	if len(rest) >= 10 {
		return rest[:10]
	}
	return ""
}

// Key identifies a gene-disease pair, for example "AARS1|MONDO:0013212".
func Key(gene, mondo string) string {
	return strings.ToUpper(gene) + "|" + mondo
}
