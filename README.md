# Rank-LRC exploratory notes and storage-coding prototypes

**AI-assisted exploratory research.** These notes are separate from the author's formal preprints. Finite checks and successful typesetting do not certify the general proofs. The storage code tests erasure arithmetic, not a deployed storage service.

## Verification Status Matrix

| Module | Category | Mechanical verification | Human line-by-line audit | Known limitations |
|---|---|---|---|---|
| [01 Free product](math-notes/01-q-matroid-free-product/) | Pure Math | PDF build only | Independent review not recorded | No proof assistant certificate |
| [02 Binary i-clubs](math-notes/02-binary-iclub-classification/) | Pure Math | Four JSON comparisons passed | **Pending Independent Human Audit / Lean 4 Formalization** | Small dimensions only. Some coding applications cite external results |
| [03 Nested codes](math-notes/03-nested-rank-lrc-rigidity/) | Algebraic Coding | Three integer audits and two polynomial scripts passed | Independent review not recorded | Fixed flag hypotheses and finite parameter checks |
| [01 Dynamic LRC](storage-engineering/01-oneway-dynamic-lrc/) | Storage Engineering | Python suite, 240 directed switches, historical summary checks and two AVX2 sizes passed in stages | Independent protocol audit not recorded | WSL2 single-core warm-cache arithmetic. Write isolation can reduce full recovery. No disk, network or crash consistency |

Please submit pull requests, counterexamples or Lean 4 formalizations, especially for the binary classification. Give the module, statement and field representation.

## Reproduction

Each module README records the commands, scope and outputs. For each TeX file run `pdflatex -interaction=nonstopmode -halt-on-error FILE.tex` three times from its directory. MiKTeX was used with automatic installation disabled. All four final logs had no warnings or errors and `pdftotext` found no double question marks. Source drafts and external submissions are not required to build the PDFs. Bibliographic priority has not been independently audited.

## How to cite / archive via Zenodo

Xiaofeng Chen. *Rank-LRC exploratory notes and storage-coding prototypes*. v0.1.0-exploratory. Specify the module and commit or archived version DOI.

Before release, confirm authorship and rights, replace the commented ORCID placeholder only with a verified identifier, and check [CITATION.cff](CITATION.cff). Publish the reviewed repository on GitHub, enable it in [Zenodo’s GitHub integration](https://zenodo.org/account/settings/github/), then create the tagged release. Check the resulting record, license scope and files before citing its version DOI. No DOI has been assigned here.

[License](LICENSE) · MIT for code, CC BY 4.0 for notes and data. [Scope decisions](EXCLUDED_ARCHIVE_LOG.md).

## 中文摘要

这里收录三份数学笔记和一个存储原型，均有 AI 辅助，独立于正式论文。二元 i-club 分类仍待逐行审查，欢迎提交反例或 Lean 证明。有限域复算只覆盖所列实例。单向写入隔离了普通更新，但可能降低全部数据的恢复率。测速只覆盖单核内存运算。
