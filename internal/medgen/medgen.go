// Package medgen reads inheritance modes from NCBI MedGen.
//
// MedGen is public NCBI data. Its relationship file MGREL.RRF links a
// condition to an inheritance mode, for example "Abetalipoproteinemia" to
// "Autosomal recessive inheritance". Conditions are identified by MedGen
// concept IDs (CUIs), which ClinVar also uses (CLNDISDB=MedGen:C0000744).
package medgen

import (
	"bufio"
	"compress/gzip"
	"errors"
	"fmt"
	"io"
	"strings"
)

// Inheritance modes. The same codes are used for ClinGen's mode of
// inheritance.
const (
	AutosomalDominant  = "AD"
	AutosomalRecessive = "AR"
	XLinkedDominant    = "XLD"
	XLinkedRecessive   = "XLR"
	XLinked            = "XL" // dominance not stated
	YLinked            = "YL"
	Mitochondrial      = "MT"
)

// Label is the display name of a mode code, or "" for an unknown code.
func Label(mode string) string {
	switch mode {
	case AutosomalDominant:
		return "Autosomal dominant"
	case AutosomalRecessive:
		return "Autosomal recessive"
	case XLinkedDominant:
		return "X-linked dominant"
	case XLinkedRecessive:
		return "X-linked recessive"
	case XLinked:
		return "X-linked"
	case YLinked:
		return "Y-linked"
	case Mitochondrial:
		return "Mitochondrial"
	}
	return ""
}

// modeCUIs maps MedGen's concept IDs for inheritance types to modes. Other
// types, such as "Sporadic" or "Somatic mutation", say nothing about what one
// inherited copy means and are left out.
var modeCUIs = map[string]string{
	"C0443147": AutosomalDominant,  // Autosomal dominant inheritance
	"C0441748": AutosomalRecessive, // Autosomal recessive inheritance
	"C1847879": XLinkedDominant,    // X-linked dominant inheritance
	"C1845977": XLinkedRecessive,   // X-linked recessive inheritance
	"C0241764": XLinked,            // X-linked inheritance
	"C0814045": YLinked,            // Y-linked inheritance
	"C0887941": Mitochondrial,      // Mitochondrial inheritance
}

// Inheritance links a condition to one inheritance mode.
type Inheritance struct {
	CUI  string // the condition's MedGen concept ID, for example "C0000744"
	Mode string // one of the mode codes above
}

// Parse reads MGREL.RRF, gzipped or not, and returns the inheritance mode of
// every condition that has one, without duplicates. The file has over a
// million lines and only a few thousand are used, so lines are filtered as
// they are read.
func Parse(r io.Reader) ([]Inheritance, error) {
	br := bufio.NewReaderSize(r, 1<<20)
	if magic, err := br.Peek(2); err == nil && magic[0] == 0x1f && magic[1] == 0x8b {
		gz, err := gzip.NewReader(br)
		if err != nil {
			return nil, fmt.Errorf("medgen: %w", err)
		}
		defer func() { _ = gz.Close() }()
		br = bufio.NewReaderSize(gz, 1<<20)
	}
	seen := map[Inheritance]bool{}
	var out []Inheritance
	sawHeader := false
	for {
		line, err := br.ReadString('\n')
		if len(line) > 0 {
			line = strings.TrimRight(line, "\r\n")
			// CUI1|AUI1|STYPE1|REL|CUI2|AUI2|REAL|RUI|SAB|SL|SUPPRESS|
			f := strings.SplitN(line, "|", 8)
			switch {
			case strings.HasPrefix(line, "#CUI1"):
				sawHeader = true
			case len(f) >= 7 && f[6] == "inheritance_type_of":
				// CUI2 is the inheritance type, CUI1 the condition.
				if mode, ok := modeCUIs[f[4]]; ok {
					in := Inheritance{CUI: f[0], Mode: mode}
					if !seen[in] {
						seen[in] = true
						out = append(out, in)
					}
				}
			}
		}
		if err != nil {
			if errors.Is(err, io.EOF) {
				break
			}
			return nil, fmt.Errorf("medgen: reading: %w", err)
		}
	}
	if !sawHeader {
		return nil, errors.New("medgen: no #CUI1 header line; is this MGREL.RRF?")
	}
	if len(out) == 0 {
		return nil, errors.New("medgen: no inheritance relations found; is this MGREL.RRF?")
	}
	return out, nil
}
