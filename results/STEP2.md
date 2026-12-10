# Step 2: prior work on this exact design

Written 2026-11-27. Rule fixed in `PLAN.md`: **stop** if a published work already
estimates per-event or speed-dependent width **and** strength jointly using
non-detections with a learned correction.

**Verdict: no such work was found, so the rule does not stop us.** This does not
show the design is new. The search was short (about nine web searches and two
literature-database searches), and most hits were read only as search summaries.

## Closest works

| Work | What it already does | What it lacks, as far as checked | How checked |
|---|---|---|---|
| Bruno and Richardson 2021, arXiv 2101.04234 | Empirical Gaussian longitude law with CME speed and energy terms. Our base model | Only CMEs that produced particles (their statement); no censored likelihood | Paper read in an earlier session |
| de Nolfo et al. 2019, arXiv 1905.12878 | Per-event periodic Gaussian fit (centre and width) across STEREO and PAMELA, above 80 MeV; lists STEREO upper limits | No width against CME speed, no selection correction and no learned correction found in the text. **How the upper limits enter the fit is not stated in the passages read** | Text extracted; fit passages read |
| Richardson, Mays and Thompson 2018, Space Weather 16, 1862, 10.1029/2018SW002032 | Tests the fixed 2014 formula on all 334 DONKI CMEs of October 2011 to July 2012 (about 85% without particles) and about 1,100 cycle 23 CMEs; skill scores | The abstract describes a test of a published formula; it mentions no refit, censored likelihood or learned correction | Abstract read (OpenAlex record). **Full text not read** |
| Richardson et al. 2014; Lario et al. 2013; Cohen et al. 2017 | Gaussian longitude fits; typical width about 43 deg | Described as fits to measured intensities | As described in de Nolfo et al. |
| Xie et al. 2019, JGR Space Physics, 10.1029/2019JA026832 (NTRS 20190034140) | Study of "large three-spacecraft widespread" SEP events: Gaussian fit giving intensity and width; adds true shock speed and true CME width to predict intensity | The sample description suggests events chosen for being seen widely, so probably few or no non-detections (**our inference**). The abstract mentions no non-detections, selection correction or machine learning. Whether the fitted spread is related to CME speed is not clear from the abstract. **Full text not read** | Abstract only (NASA record text, also supplied by the user) |
| Kihara et al. 2020, ApJ 900, 75, 10.3847/1538-4357/aba621 | Wider longitude range for faster CMEs | Not checked for method | Reference confirmed in Crossref; finding from earlier session notes |

## What remains, if the reading above holds

Not found together in any work:

1. non-detections entered as censored terms in a likelihood;
2. a correction for the catalog listing only eruptions detected somewhere;
3. width and strength allowed to change with CME speed and estimated jointly,
   with random per-eruption differences in strength, centre and width;
4. a learned correction on top (not built here yet).

Items 1 to 3 are standard statistics (censored and truncated regression with
random effects) applied to this problem. A paper should present them that way.

## Wording limits

- Do not claim that "faster CMEs spread particles wider" is new. It has been
  reported, and our own earlier check showed a fixed width plus stronger fast
  events can reproduce the observed pattern.
- Do not write "first" without reading Richardson, Mays and Thompson 2018 and
  Xie et al. 2019 in full.
- Correction (2026-11-27): an earlier attempt used the wrong DOI for the 2018
  paper, 10.1029/2018SW002018, which belongs to McGranaghan et al. on
  ionospheric scintillation. It had not been checked. The correct DOI,
  10.1029/2018SW002032, is confirmed in Crossref. OpenAlex lists it as open
  access on the publisher's site, which had refused our automated request, so it
  needs to be opened in a browser. For Xie et al. the NTRS record offers no
  download and one search found no open copy.
