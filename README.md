# Binary period check

**Three binary stars with white dwarfs have a wrong orbital period in the International Variable Star Index (VSX). For two of them the published period is off by less than 0.1%, enough to lose every eclipse within weeks. For the third, SDSS J1158+1529, the true period is 5.4 times longer.**

We compared the published periods of binaries containing a white dwarf with seven years of public photometry from the Zwicky Transient Facility (ZTF), then checked the ones that disagree.

![Light curves folded at the published and measured periods](figures/folded.png)

## Findings

Seen on 30 December 2026.

| Star | Type | Period in VSX (d) | Measured (d) | Also seen in |
|---|---|---|---|---|
| OZ Dra (SDSS J132723.39+652854.3) | eclipsing, SW Sex | 0.136647 | **0.1367596(1)** | Gaia DR4 |
| BS Tri | eclipsing polar | 0.0668501 | **0.06686867(2)** | Gaia DR4 (weaker) |
| SDSS J115857.33+152921.4 | white dwarf + M3, reflection | 0.06666328 | **0.360058(4)** | Gaia DR4 |

The number in brackets is the uncertainty in the last digit. How much of the brightness change each period explains:

| Star | Published period | Measured period |
|---|---|---|
| OZ Dra | 1% | 68% |
| BS Tri | 2% | 46% |
| SDSS J1158+1529 | 0.6% | 16% |

- **OZ Dra:** folded at the published period, the eclipses are spread over the whole orbit. At the new one they fall in a single place, 2 magnitudes deep. The likely origin is a wrong count of orbits between observing seasons.
- **BS Tri:** the later value of Borisov et al. (2015), 0.0668810424 d, does not fit either. [Kolbin et al. (2022)](https://arxiv.org/abs/2212.12464) had already noted that its ephemeris "could not successfully predict the time of eclipses", and could not compute a new one.
- **SDSS J1158+1529:** the published value comes from the Catalina survey ([Parsons et al. 2013](https://arxiv.org/abs/1211.0316)), where the change was only 0.05 mag. Nights on the ground also allow 0.265 d and 0.209 d. Gaia DR4, which has no day and night cycle, picks 0.36006 d without any starting guess.

**Not an error: OR And.** VSX lists 0.1359 d and the data show 0.12524 d. This is an open discussion, not a mistake: [Bruch (2023)](https://arxiv.org/abs/2308.16106) reads 0.12524 d as a superhump and keeps 0.1357 d as the orbit.

## Find what you need

| You want | Go to |
|---|---|
| The periods, with uncertainties | [`results/periods.csv`](results/periods.csv) |
| The script | [`code/check_periods.py`](code/check_periods.py) |
| The message to VSX | [`notice_to_vsx.md`](notice_to_vsx.md) |

## Reproduce

```bash
python code/check_periods.py
```

Python 3, numpy, pandas, matplotlib. It downloads the ZTF light curves and rebuilds the table and the figure in about a minute.

## Limits

- Independent work, not peer reviewed.
- The uncertainties come from resampling whole nights. They do not cover a real change of the period over the years.
- For SDSS J1158+1529 we assume one brightness wave per orbit, as in the original paper.

## Cite and reuse

See [`CITATION.cff`](CITATION.cff). Code under the [MIT licence](LICENSE). Data from ZTF (IRSA), Gaia DR4 (ESA) and VSX (AAVSO).
