# ReproCheck 🔍

**Systematic reproducibility assessments of published research**

This repository contains detailed reproducibility analyses of influential research papers, verifying calculations, reproducing statistical analyses, and documenting discrepancies to promote transparency and improve research reliability.

## 📋 Purpose

Many published studies contain calculation errors, methodological discrepancies, or irreproducible results that go undetected. ReproCheck aims to:

- ✅ **Verify** calculations and statistical analyses from published papers
- 📊 **Reproduce** results using reported data and methods
- 📝 **Document** discrepancies and potential errors
- 🔬 **Promote** research transparency and reproducibility
- 🤝 **Contribute** constructively to scientific accuracy

## 🗂️ Case Studies

### 1. Bucher et al. (1997) - Indirect Treatment Comparisons

**Paper:** Bucher HC, Guyatt GH, Griffith LE, Walter SD. *The Results of Direct and Indirect Treatment Comparisons in Meta-Analysis of Randomized Controlled Trials.* J Clin Epidemiol. 1997;50(6):683-691.

**Status:** ⚠️ Multiple discrepancies identified

**Key Findings:**
- 3/23 individual study ORs had >25% calculation errors
- Published indirect comparison OR (0.37) cannot be reproduced using the described Bucher method
- Correct calculation yields OR = 0.54, a 46% difference
- Discrepancy changes the paper's main conclusion about inconsistency between direct and indirect evidence

**Files:**
- 📁 [`bucher1997/`](./bucher1997/) - Complete analysis
- 📄 [`bucher1997/analysis.R`](./bucher1997/analysis.R) - Full reproducibility script
- 📄 [`bucher1997/data/`](./bucher1997/data/) - Extracted data
- 📄 [`bucher1997/results/`](./bucher1997/results/) - Output files and figures
- 📝 [`bucher1997/FINDINGS.md`](./bucher1997/FINDINGS.md) - Detailed summary

---

## 🚀 Getting Started

### Prerequisites

Each case study folder contains its own `requirements.txt` or package dependencies. Generally, you'll need:

- R (≥ 4.0.0) or Python (≥ 3.8)
- Common statistical packages (specified in each analysis)

### Running an Analysis
```bash
