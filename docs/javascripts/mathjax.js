// MathJax for pymdownx.arithmatex (generic mode); macros of the LaTeX manual
window.MathJax = {
  loader: { load: ["[tex]/boldsymbol"] },
  tex: {
    packages: { "[+]": ["boldsymbol"] },
    inlineMath: [["\\(", "\\)"]],
    displayMath: [["\\[", "\\]"]],
    processEscapes: true,
    processEnvironments: true,
    macros: {
      br: "\\mathbf{r}", bR: "\\mathbf{R}", bk: "\\mathbf{k}", bQ: "\\mathbf{Q}", bG: "\\mathbf{G}",
      bra: ["\\langle #1|", 1], ket: ["|#1\\rangle", 1], ang: "\\text{Å}"
    }
  },
  options: { ignoreHtmlClass: ".*|", processHtmlClass: "arithmatex" }
};
document$.subscribe(() => {
  MathJax.startup.output.clearCache();
  MathJax.typesetClear();
  MathJax.texReset();
  MathJax.typesetPromise();
});
