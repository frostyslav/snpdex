// Package efo reads the GWAS Catalog's trait category file,
// gwas-efo-trait-mappings.tsv, which assigns every trait to a parent category
// of the Experimental Factor Ontology, such as "Cancer" or "Lipid or
// lipoprotein measurement".
//
// The file is published by EMBL-EBI under the terms at
// https://www.ebi.ac.uk/about/terms-of-use/
package efo

import (
	"bufio"
	"errors"
	"fmt"
	"io"
	"strings"
)

// Mapping assigns a trait name to a category.
type Mapping struct {
	Trait    string // lowercase; either the catalog's reported trait or its ontology term
	Category string
}

// Parse reads the tab-separated file. Each row names the reported trait, the
// ontology term and the parent category. Both names are returned as traits,
// because associations carry the ontology term when the catalog has one and
// the reported trait otherwise. Duplicates are removed.
func Parse(r io.Reader) ([]Mapping, error) {
	sc := bufio.NewScanner(r)
	sc.Buffer(make([]byte, 1<<20), 16<<20)
	if !sc.Scan() {
		if err := sc.Err(); err != nil {
			return nil, fmt.Errorf("efo: reading header: %w", err)
		}
		return nil, errors.New("efo: the file is empty")
	}
	cols := map[string]int{}
	for i, h := range strings.Split(strings.TrimSuffix(sc.Text(), "\r"), "\t") {
		cols[strings.TrimSpace(strings.TrimPrefix(h, "\ufeff"))] = i
	}
	reported, hasReported := cols["Disease trait"]
	term, hasTerm := cols["EFO term"]
	parent, hasParent := cols["Parent term"]
	if !hasReported || !hasTerm || !hasParent {
		return nil, errors.New(`efo: missing a "Disease trait", "EFO term" or "Parent term" column; is this gwas-efo-trait-mappings.tsv?`)
	}
	seen := map[Mapping]bool{}
	var out []Mapping
	for sc.Scan() {
		f := strings.Split(strings.TrimSuffix(sc.Text(), "\r"), "\t")
		get := func(i int) string {
			if i < len(f) {
				return strings.TrimSpace(f[i])
			}
			return ""
		}
		category := get(parent)
		if category == "" {
			continue
		}
		for _, t := range []string{get(reported), get(term)} {
			m := Mapping{Trait: strings.ToLower(t), Category: category}
			if t != "" && !seen[m] {
				seen[m] = true
				out = append(out, m)
			}
		}
	}
	if err := sc.Err(); err != nil {
		return nil, fmt.Errorf("efo: %w", err)
	}
	if len(out) == 0 {
		return nil, errors.New("efo: no trait categories found; is this gwas-efo-trait-mappings.tsv?")
	}
	return out, nil
}
