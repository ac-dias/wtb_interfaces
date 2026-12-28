#!/usr/bin/env python3
"""Writes options/<script>.tex and options/<script>.md: the command-line options of every converter of
../../source, read from its argparse parser (the same help text as `--help`), as LaTeX tables for the manual
and Markdown tables for the web site (docs/, MkDocs; included in the pages with `--8<-- "<script>.md"`).

    python3 make_options.py          # run it again whenever an option changes

The scripts are executed until they call parse_args (the parser is captured there), so this needs a
Python with the imports done at the top of each script (numpy; sisl for siesta2wtb.py; ...). A script
that cannot be loaded is reported and its table is left as it was.
"""
import argparse
import os
import re
import runpy
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent.parent / "source"
OUT = HERE / "options"

SCRIPTS = ["aims2wtb.py", "crystal2wtb.py", "crystal2wtb-soc.py", "dftb2wtb.py", "siesta2wtb.py", "siesta2wtb-hsx.py", "honpas2wtb-hsx.py",
           "openmx2wtb.py", "abacus2wtb.py", "cp2k2wtb.py", "gaussian2wtb.py", "pyscf2wtb.py",
           "gpaw2wtb.py", "turbomole2wtb.py", "yaehmop2wtb.py", "paoflow2wtb.py", "wannier2wtb.py", "phonopy2wtb.py", "lowdin2wtb.py"]

UNICODE = {"Å": r"\AA{}", "ω": r"$\omega$", "Γ": r"$\Gamma$", "²": r"$^2$", "³": r"$^3$", "≤": r"$\le$",
           "≥": r"$\ge$", "→": r"$\to$", "×": r"$\times$", "−": "-", "–": "--", "—": "---", "·": r"$\cdot$",
           "ξ": r"$\xi$", "σ": r"$\sigma$", "μ": r"$\mu$", "⟨": r"$\langle$", "⟩": r"$\rangle$",
           "’": "'", "“": "``", "”": "''", "½": r"$\frac12$"}
SPECIAL = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#", "_": r"\_",
           "{": r"\{", "}": r"\}", "~": r"\textasciitilde{}", "^": r"\textasciicircum{}",
           "<": r"\textless{}", ">": r"\textgreater{}", "|": r"\textbar{}"}


# help texts that point to the docstring of the script ("see above"): the manual says it here
OVERRIDE = {("gaussian2wtb.py", "--efermi"): "energy zero in eV [the midgap, or the Fermi level, of a k mesh "
            "(--fermi-mesh) filled with the electrons of the run]"}


class Got(Exception):
    pass


def esc(text):
    out = []
    for c in " ".join(str(text).split()):
        out.append(SPECIAL.get(c) or UNICODE.get(c) or c)
    return "".join(out).replace("--", "-{}-")


def tt(text):
    """typewriter text that may break after / , = and before --"""
    s = esc(text)
    for c in ("/", ",", "="):
        s = s.replace(c, c + r"\allowbreak{}")
    return r"\texttt{" + s + "}"


def parser_of(script):
    captured = {}
    orig = argparse.ArgumentParser.parse_args

    def grab(self, args=None, namespace=None):
        captured["p"] = self
        raise Got()

    argparse.ArgumentParser.parse_args = grab
    argv, path = sys.argv, list(sys.path)
    sys.argv = [str(script)]
    sys.path.insert(0, str(script.parent))
    try:
        runpy.run_path(str(script), run_name="__main__")
    except Got:
        pass
    finally:
        argparse.ArgumentParser.parse_args = orig
        sys.argv, sys.path = argv, path
    return captured["p"]


def value_of(a):
    if a.nargs == 0 or isinstance(a, (argparse._StoreTrueAction, argparse._StoreFalseAction,
                                      argparse._VersionAction)):
        return ""
    if a.metavar:
        if isinstance(a.metavar, tuple):
            return " ".join(a.metavar)
        if isinstance(a.nargs, int) and a.nargs > 1:
            return " ".join([a.metavar] * a.nargs)
        return a.metavar
    if a.choices:
        return "|".join(map(str, a.choices))
    v = a.dest.upper()
    if isinstance(a.nargs, int) and a.nargs > 1:
        return " ".join([v] * a.nargs)
    if a.nargs in ("*", "+"):
        return v + " ..."
    if a.nargs == "?":
        return f"[{v}]"
    return v


def md_code(text):
    return "`" + " ".join(str(text).split()) + "`"   # a | inside a code span does not split the row


def md_text(text):
    """help text for a Markdown table cell; the options it mentions (--name) as code"""
    t = " ".join(str(text).split()).replace("|", "\\|").replace("<", "&lt;").replace(">", "&gt;")
    return re.sub(r"(?<![\w`-])(--[A-Za-z][\w-]*)", r"`\1`", t)


def rows_of(p, script):
    """(option, value, help) of every action of the parser"""
    rows = []
    for a in p._actions:
        if isinstance(a, argparse._HelpAction):
            continue
        name = ", ".join(a.option_strings) if a.option_strings else a.dest
        h = a.help or ""
        if "%(default)" in h:
            h = h % {"default": a.default}
        h = OVERRIDE.get((script, a.option_strings[0] if a.option_strings else a.dest), h)
        if isinstance(a, argparse._VersionAction):
            h = "show the version and exit"
        if not a.option_strings:
            h = "(positional) " + h
        rows.append((name, value_of(a), h))
    return rows


def table(p, script):
    rows = [f"{tt(n)} & {tt(v) if v else '---'} & {esc(h)} \\\\" for n, v, h in rows_of(p, script)]
    head = (r"\begin{optiontable}" "\n")
    return head + "\n".join(rows) + "\n" + r"\end{optiontable}" + "\n"


def main():
    OUT.mkdir(exist_ok=True)
    ok = True
    for s in SCRIPTS:
        script = SOURCE / s
        try:
            p = parser_of(script)
        except BaseException as e:          # noqa: BLE001  (SystemExit of a missing import, ...)
            print(f"{s}: not loaded ({type(e).__name__}: {e})")
            ok = False
            continue
        dest = OUT / (Path(s).stem + ".tex")
        dest.write_text(f"% generated by make_options.py from {s}: do not edit\n" + table(p, s))
        md = ["| option | value | what it does |", "|---|---|---|"]
        md += [f"| {md_code(n)} | {md_code(v) if v else '—'} | {md_text(h)} |" for n, v, h in rows_of(p, s)]
        (OUT / (Path(s).stem + ".md")).write_text(
            f"<!-- generated by make_options.py from {s}: do not edit -->\n" + "\n".join(md) + "\n")
        print(f"{s}: {dest.relative_to(HERE)} and .md")
    return 0 if ok else 1


if __name__ == "__main__":
    os.chdir(HERE)
    sys.exit(main())
