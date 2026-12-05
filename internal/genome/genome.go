// Package genome reads raw genotype files exported by consumer DNA chip
// services (23andMe, AncestryDNA, MyHeritage, FamilyTreeDNA) and normalizes
// them into a single in-memory representation.
package genome

import (
	"sort"
	"strings"
)

// Format identifies the layout of a raw data file.
type Format string

const (
	FormatUnknown    Format = ""
	Format23andMe    Format = "23andme"
	FormatAncestry   Format = "ancestrydna"
	FormatMyHeritage Format = "myheritage" // also FamilyTreeDNA, which uses the same layout
)

// Call is one genotype call. The two alleles are stored sorted, so a
// heterozygous AG and GA call are identical.
type Call struct {
	RSID  string
	Chrom string
	Pos   int
	A1    byte
	A2    byte
}

// NoCall reports whether neither allele was called.
func (c Call) NoCall() bool { return c.A1 == '-' && c.A2 == '-' }

// Genotype formats the call for display, for example "A/G".
func (c Call) Genotype() string {
	return string(c.A1) + "/" + string(c.A2)
}

// Raw formats the call as the compact two-letter form used by 23andMe, for
// example "AG". A no-call is "--".
func (c Call) Raw() string { return string([]byte{c.A1, c.A2}) }

// Meta describes where a genome came from.
type Meta struct {
	Format     Format `json:"format"`
	Build      string `json:"build,omitempty"`
	Source     string `json:"source,omitempty"`
	ImportedAt string `json:"imported_at,omitempty"`
}

// Genome is a normalized set of calls, sorted by rsID.
type Genome struct {
	Meta  Meta   `json:"meta"`
	Calls []Call `json:"calls"`
}

// Sort orders calls by rsID so Lookup can binary-search them.
func (g *Genome) Sort() {
	sort.Slice(g.Calls, func(i, j int) bool { return g.Calls[i].RSID < g.Calls[j].RSID })
}

// Lookup finds a call by lowercase rsID. The genome must be sorted.
func (g *Genome) Lookup(rsid string) (Call, bool) {
	i := sort.Search(len(g.Calls), func(i int) bool { return g.Calls[i].RSID >= rsid })
	if i < len(g.Calls) && g.Calls[i].RSID == rsid {
		return g.Calls[i], true
	}
	return Call{}, false
}

// Len returns the number of calls.
func (g *Genome) Len() int {
	if g == nil {
		return 0
	}
	return len(g.Calls)
}

// IDs returns every rsID in the genome, in sorted order.
func (g *Genome) IDs() []string {
	ids := make([]string, len(g.Calls))
	for i, c := range g.Calls {
		ids[i] = c.RSID
	}
	return ids
}

// validAllele lists the single-character alleles we accept. D and I are the
// deletion and insertion markers used for indels; "-" is a no-call.
func validAllele(b byte) bool {
	switch b {
	case 'A', 'C', 'G', 'T', 'D', 'I', '-':
		return true
	}
	return false
}

// NormalizeAlleles turns one or two vendor allele fields into a call:
//   - "0" and "" mean no-call
//   - a missing second allele on a single-allele call (X, Y, MT) mirrors the first
//   - any unrecognized allele collapses to a no-call
//
// The returned alleles are sorted. The second return value reports whether an
// unrecognized allele was replaced.
func NormalizeAlleles(a1, a2 string) (b1, b2 byte, invalid bool) {
	conv := func(s string) (byte, bool) {
		s = strings.ToUpper(strings.TrimSpace(s))
		if s == "" || s == "0" || s == "-" {
			return '-', false
		}
		if len(s) == 1 && validAllele(s[0]) {
			return s[0], false
		}
		return '-', true
	}
	var bad1, bad2 bool
	b1, bad1 = conv(a1)
	b2, bad2 = conv(a2)
	invalid = bad1 || bad2
	if b2 == '-' && b1 != '-' && !bad2 {
		b2 = b1
	}
	if b1 > b2 {
		b1, b2 = b2, b1
	}
	return b1, b2, invalid
}

// chromOrder gives the sort rank of a chromosome name.
func chromOrder(c string) int {
	switch c {
	case "X":
		return 23
	case "Y":
		return 24
	case "MT":
		return 25
	}
	n := 0
	for _, r := range c {
		if r < '0' || r > '9' {
			return 100
		}
		n = n*10 + int(r-'0')
	}
	if n == 0 {
		return 100
	}
	return n
}

// ByPosition returns the calls ordered by chromosome, then position.
func (g *Genome) ByPosition() []Call {
	out := make([]Call, len(g.Calls))
	copy(out, g.Calls)
	sort.SliceStable(out, func(i, j int) bool {
		ci, cj := chromOrder(out[i].Chrom), chromOrder(out[j].Chrom)
		if ci != cj {
			return ci < cj
		}
		if out[i].Pos != out[j].Pos {
			return out[i].Pos < out[j].Pos
		}
		return out[i].RSID < out[j].RSID
	})
	return out
}
