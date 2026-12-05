// Command snpdex reads a consumer DNA raw data file and shows what ClinVar,
// ClinPGx and the GWAS Catalog say about your variants, entirely on your own
// machine.
package main

import (
	"errors"
	"flag"
	"fmt"
	"io"
	"log/slog"
	"os"
	"path/filepath"
	"runtime"
	"strings"
)

// version is set at build time with -ldflags "-X main.version=...".
var version = "dev"

const usage = `snpdex %s: explore your raw DNA data against ClinVar, ClinPGx and the GWAS Catalog, locally.

Usage:
  snpdex <command> [flags]

Commands:
  serve        Start the web interface (default http://127.0.0.1:8080)
  import       Import a raw data file from 23andMe, AncestryDNA, MyHeritage or FamilyTreeDNA
  convert      Write a raw data file as a normalized, sorted TSV (rsid, chromosome, position, genotype)
  update       Download ClinVar, ClinPGx and the GWAS Catalog, or import them from files
  stats        Print a summary and your top findings
  healthcheck  Check a running server (for container health checks)
  version      Print the version

Run "snpdex <command> -h" for the flags of a command.

Data lives in the directory given by --data-dir or $SNPDEX_DATA_DIR
(default: %s).
`

func main() {
	os.Exit(run(os.Args[1:], os.Stdout, os.Stderr))
}

func run(args []string, stdout, stderr io.Writer) int {
	if len(args) == 0 || args[0] == "-h" || args[0] == "--help" || args[0] == "help" {
		fmt.Fprintf(stderr, usage, version, defaultDataDir())
		if len(args) == 0 {
			return 2
		}
		return 0
	}
	cmd, rest := args[0], args[1:]
	var err error
	switch cmd {
	case "serve":
		err = cmdServe(rest, stdout, stderr)
	case "import":
		err = cmdImport(rest, stdout, stderr)
	case "convert":
		err = cmdConvert(rest, stdout, stderr)
	case "update":
		err = cmdUpdate(rest, stdout, stderr)
	case "stats":
		err = cmdStats(rest, stdout, stderr)
	case "healthcheck":
		err = cmdHealthcheck(rest, stdout, stderr)
	case "version", "--version", "-v":
		fmt.Fprintln(stdout, "snpdex", version)
	default:
		fmt.Fprintf(stderr, "snpdex: unknown command %q\n\n", cmd)
		fmt.Fprintf(stderr, usage, version, defaultDataDir())
		return 2
	}
	switch {
	case err == nil:
		return 0
	case errors.Is(err, flag.ErrHelp):
		return 0
	}
	var ue usageError
	if errors.As(err, &ue) {
		fmt.Fprintf(stderr, "snpdex %s: %v\n", cmd, err)
		return 2
	}
	fmt.Fprintf(stderr, "snpdex %s: %v\n", cmd, err)
	return 1
}

// usageError marks a mistake in how a command was called.
type usageError string

func (e usageError) Error() string { return string(e) }

// defaultDataDir picks the per-user data directory for the platform.
func defaultDataDir() string {
	if d := os.Getenv("SNPDEX_DATA_DIR"); d != "" {
		return d
	}
	if x := os.Getenv("XDG_DATA_HOME"); x != "" {
		return filepath.Join(x, "snpdex")
	}
	home, err := os.UserHomeDir()
	if err != nil {
		return "snpdex-data"
	}
	switch runtime.GOOS {
	case "darwin":
		return filepath.Join(home, "Library", "Application Support", "snpdex")
	case "windows":
		if d, err := os.UserConfigDir(); err == nil {
			return filepath.Join(d, "snpdex")
		}
	}
	return filepath.Join(home, ".local", "share", "snpdex")
}

// newFlagSet creates a flag set that reports its own errors.
func newFlagSet(name string, stderr io.Writer) *flag.FlagSet {
	fs := flag.NewFlagSet("snpdex "+name, flag.ContinueOnError)
	fs.SetOutput(stderr)
	return fs
}

func dataDirFlag(fs *flag.FlagSet) *string {
	return fs.String("data-dir", defaultDataDir(), "directory for the database with your genome and the reference data")
}

func envOr(key, def string) string {
	if v := os.Getenv(key); v != "" {
		return v
	}
	return def
}

func newLogger(w io.Writer, level string) *slog.Logger {
	var l slog.Level
	switch strings.ToLower(level) {
	case "debug":
		l = slog.LevelDebug
	case "warn":
		l = slog.LevelWarn
	case "error":
		l = slog.LevelError
	default:
		l = slog.LevelInfo
	}
	return slog.New(slog.NewTextHandler(w, &slog.HandlerOptions{Level: l}))
}

// userAgent identifies snpdex when downloading reference data.
func userAgent() string {
	return "snpdex/" + version + " (+https://github.com/frostyslav/snpdex)"
}
