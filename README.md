# In Vivo Measurement of Backscattered Optical Signal Variability Associated With Arterial Pressure

Maria Fernanda Carvajal Guerrero ⁺, Leidy Johana Rojas ⁺, and David A. Miranda ⁺

⁺ Universidad Industrial de Santander, Bucaramanga 680002, Colombia

Corresponding author: David A. Miranda (e-mail: dalemir@uis.edu.co).

This repository contains the compact experimental and derived data, metadata,
and Python code required to reproduce the data-driven figures presented in the
accompanying article. It is limited to figure reproduction and does not contain
the complete signal-processing pipeline, all research scripts, or the complete
participant-level dataset.

All participant-related information included in this public repository is
anonymized. Public release of these compact figure-reproduction data was covered
by the institutional ethics approval granted by the Research Ethics Committee of
the *Universidad Industrial de Santander* (*Comite de Etica en Investigacion
Cientifica*, CEINCI).

The repository supports reproduction of Figures 2--6. Figure 1 is a schematic
and photograph of the experimental system and is therefore not generated from
the data in this repository.

## Contents

- `data_visualization.ipynb`: notebook for reproducing Figures 2--6.
- `data/filter_response.csv`: frequency response of the standalone filter and
  FEDSita with and without the opaque cover.
- `data/p27l_raw_signal.npz`: representative 60 s raw acquisition.
- `data/p27l_filtered_window.npz`: representative processed segment used for
  autocorrelation.
- `data/p27l_filtered_signal.npz`: representative processed acquisition used
  for cardiac-cycle ensemble averaging.
- `data/pressure_variability.csv`: 32 pressure-phase observations used to
  reproduce the fixed-effects model visualization.
- `data/metadata.json`: sampling parameters, heart-rate information, and filter
  model parameters.
- `scr/visualization_methods.py`: reusable Python functions required to
  display the figures.
- `requirements.txt`: Python dependencies.

## Figure Reproduction

- Figure 2: frequency-response data.
- Figure 3: representative raw optical signal.
- Figure 4: representative processed signal and autocorrelation.
- Figure 5: 58-window aligned ensemble cardiac cycle from a representative
  processed acquisition.
- Figure 6: pressure-variability observations and fixed-effects visualization.

Run `data_visualization.ipynb` from the repository root. The notebook reads
files from `data/` and imports reusable plotting and analysis functions from
`scr/visualization_methods.py`. It displays the reproduced figures inline and
does not write figure files by default.

Computational audits, full participant-level processing, and Monte Carlo
propagation used for metrological validation are outside the lightweight public
visualization workflow.

## Data Availability and Privacy

The study protocol was reviewed and approved by the Research Ethics Committee of
the Universidad Industrial de Santander (Comite de Etica en Investigacion
Cientifica, CEINCI-UIS). All participants provided written informed consent
before inclusion. Participant records and clinical data were anonymized and
stored securely. The complete participant-level clinical dataset is not publicly
available because of participant consent and institutional ethics restrictions.
De-identified data may be shared with qualified researchers upon reasonable
request, subject to institutional review and an appropriate data-sharing
agreement.

## Methodological Authorship

The study design, original signal-processing methods, and scientific algorithms
were developed by the article authors. This repository packages only the compact
materials needed to reproduce the article's data-driven figures.

## Citation

Zenodo DOI and recommended citation will be added after archival.
