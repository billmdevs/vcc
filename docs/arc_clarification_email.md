To: help@virtualcellchallenge.org
Subject: Final entries: may predicted cells start from resampled control cells?

Hello Virtual Cell Challenge team,

Team "Bill M" (billmorrissonjr@gmail.com) has a short rules question for our final entry (contexts D/E/F).

Our model predicts each perturbation's expression changes. To turn those predictions into 400 cells per
perturbation, we are considering two ways of generating the base cells:

1. Resampling: draw cells at random from the released control cells of the same context (context_D/E/F.h5ad),
   rescale each to a common library size, then adjust every gene's counts so the group matches our predicted
   profile and predicted differential expression. No submitted cell is an unmodified control cell, but each starts
   from a released control cell's count vector.
2. Fully model-generated: draw every cell from a per-gene negative-binomial model (and a library-size model) fitted
   to the released controls, so no released count vector is reused. This is what our current final entry does.

Given the rule that entries must not include experimental laboratory results, and the Data page's note that
control cells are model-only inputs: is option 1 permitted for final entries? A short yes or no is enough.

The same question was asked in Discord (#submission, 2026-10-09, "Constructing predicted cells: is resampling the
provided NTC cells allowed?") but has no answer from the organizers.

Thank you,
Bill Morrisson
Team "Bill M"
