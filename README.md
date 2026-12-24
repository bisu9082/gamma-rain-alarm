# Alarm rules for gamma dose-rate networks in rain

Code for the paper "Rain-specific and single alarm thresholds in gamma dose-rate networks: detection of releases at matched false-alarm rates" (manuscript in preparation). It rebuilds every number from public raw data. Raw data are not included; the result tables are in `out/` and the figures in `figures/`.

    pip install -r requirements.txt      # also needs curl and pdftotext (poppler)
    python 1_download.py                 # about 15 min, writes ./raw
    python 2_shapes.py                   # dose-rate shapes from March 2011
    python 3_analyse.py                  # main analysis, about 1.5 min
    python 4_tables.py                   # tables with intervals, about 7 min
    python 5_supplement.py               # pre-specified tests, ablation, sensitivity, about 4 min
    python 6_stamp_check.py              # meaning of the RadNet time stamp, under 1 min
    python 7_figures.py                  # figures, about 1 min
    python 8_dry_alarms.py               # time of day of dry-weather alarms, under 1 min
    python 9_supplement_tables.py        # tables of the supplementary material (LaTeX)
    python 10_alarm_share.py             # division of false alarms between wet and dry hours, about 5 min
    python 11_background.py              # thresholds relative to the background of each station
    python 12_rain_alone.py              # alarms that rain alone would have raised, about 1 min
    python 13_operating_curves.py        # detection against the false-alarm rate, about 3 min
    python 14_further_hypotheses.py      # hypotheses H1 and H2, and groups of neighbouring stations, under 1 min
    python 15_limit_parts.py             # parts of the detection limit: noise, dry weather, rain, about 1 min

Run the scripts in this folder and in this order. Results are written to `out/`. Random seeds are fixed.

Figures in the paper: 1 = `fig1`, 2 = `fig7`, 3 = `fig2`, 4 = `fig6`, 5 = `fig3`, 6 = `fig4`, 7 = `fig5`; supplement: S1 = `figS1`. Table S8 is taken from `out/further.csv`.

| Source | Used for | Where |
|---|---|---|
| US EPA RadNet | hourly dose rate, 53 stations | epa.gov/radnet |
| STUK and FMI open data (CC BY 4.0) | 10 min dose rate and rain, 27 stations | opendata.fmi.fi |
| NOAA Integrated Surface Database | hourly rain at US airports | noaa-global-hourly-pds.s3.amazonaws.com |
| Fukushima Prefecture | dose rate in March 2011 | pref.fukushima.lg.jp; the seven-city file comes from an archived copy at okumuralab.org |

`raw_manifest.csv` lists size and SHA-256 of each file as downloaded on 23 December 2026. Agencies may revise their files.

Assumption to know about: a RadNet time stamp is read as the end of the averaging hour.

Licence: MIT for the code. Finnish data are used under CC BY 4.0 (STUK and the Finnish Meteorological Institute).

Cite as: Shin, M., Lee, J., Park, J., Lee, S., Lee, Y., Kang, K. (2026). Alarm rules for gamma dose-rate networks in rain (v1.0.3). Zenodo. https://doi.org/10.5281/zenodo.25566777 (this DOI always leads to the latest version)
