# Project 10 review
Based on Dr Mohamed Issa’s 2026–27 portfolio, common rules, Project 10 and the recommended 100-mark rubric. Evidence locations describe this package. No marks are claimed.

| Requirement | Evidence |
|---|---|
| Labelled FASTA and multiple unknowns | birds/reference.fasta, core.fasta, app.api parse and browser batch selector |
| Compare every reference | core.classify iterates the entire selected dictionary. Demo and Full counts are displayed. |
| Similarity, distance, alignment, top-two gap | DNA identification and Alignment pages, report p. 3 |
| Uncertainty and justification | core.decision, thresholds.py, results/thresholds.csv and report p. 5 |
| Controlled substitution, insertion, deletion | evaluate.py, synthetic.fasta, synthetic.csv and confusion.csv under results |
| Minimum success | 14 of 14 original synthetic labels recovered. results/tables.json groups accuracy by nearest distance and edits applied. Real duplicate strings can tie. |
| Algorithmic correctness / 25 | Manual Myers and Needleman–Wunsch. Prefix coordinates and example on p. 3. |
| Biological interpretation / 15 | Report pp. 2, 5–6. Q0009 and missing taxa. |
| Validation / 15 | tests/test_project.py, known answers, independent matrix comparison and metadata checks |
| Software / 15 | README, Python 3.10+, standard library, relative paths, run.bat and offline UI |
| Evaluation / 10 | Seed 10, raw results, mean time, synthetic controls, separate real groups |
| Team process / 10 | Team Responsibilities.docx maps months 1–4 to weeks 1–4, 5–8, 9–12 and 13–16. Students must supply names, real commits, weekly work, reviews and decisions. |
| Communication / 10 | Project Report, User Guide, Presentation and Q0009 demo. Each student must perform the viva. |
| Reviews | Week 2 proposal, 4 design, 8 prototype, 12 integration, 16 final. Templates are blank pending actual team evidence. |

Complete results cover 1,348 real queries and 1,270 references in results/full.csv. All 16 tests passed in the release environment. See report pages 7–8 for the full benchmark and original Windows screenshots. The revised batch launcher and layout need a Windows check. No Git history or remote files were changed.
