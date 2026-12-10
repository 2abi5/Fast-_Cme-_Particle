# Deviations (c25tg stage)

2026-12-09 14:05, after the 60 counted fits and before any paper number was taken from them: a post-processor
(post_c25tg.py) was added to turn the fits into the schema the paper's generator reads, and the code was re-locked
with it in the hash. No fit was re-run and no fit changed: every field it writes is a function of the stored theta,
its standard errors and the study constants the counted C25T stage registered, except the within-fit correlation
matrix of the full fit, which is one sandwich evaluation at the resolved grid. The row file of the 60 fits keeps
the hash it was written under (rows_c78fc97895db.jsonl) and the result file records both hashes. The rules' compute
section says the generator reads the new file "for every C25T macro it already defines", while its reading rule
names a specific list (the late core ratio, the likelihood ratios, Figure 6(b), the late-period table row); the two
are in tension, and the broader reading is followed, which is why the full schema is reproduced here rather than
only the four items.
