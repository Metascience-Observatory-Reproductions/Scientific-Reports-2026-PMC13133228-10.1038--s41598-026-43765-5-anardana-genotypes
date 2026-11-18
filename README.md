# Reproducing data in "Nutritional and regional assessment of wild anardana (Punica granatum L.) genotypes from the Pir Panjal range with implications for genetic resource utilization" with a random number generator

## Paper

Parshant Bakshi, Neha Sharma, Kiran Kour, Muzaffar Mir, Deep ji Bhat, Peer Mohsin, Bharat Bhushan, Jameel M. Al-Khayri, Zahid Nabi Sheikh, and Mehdi Rahimi, "Nutritional and regional assessment of wild anardana (Punica granatum L.) genotypes from the Pir Panjal range with implications for genetic resource utilization," *Scientific Reports*, 2026, 16:13949.
DOI: [10.1038/s41598-026-43765-5](https://doi.org/10.1038/s41598-026-43765-5) · Europe PMC: [PMC13133228](https://europepmc.org/article/PMC/PMC13133228)

## Tables 2, 3, and 4

Tables 2, 3, and 4 report the physiochemical, phytochemical, and mineral composition (`mean ± standard deviation`) of 50 wild *Punica granatum* L. (anardana) genotypes (`Ramban-G1`–`Ramban-G20`, `Poonch-G1`–`Poonch-G15`, and `Rajouri-G1`–`Rajouri-G15`) across 22 traits (1,100 `mean ± SD` cells in total):

- **Table 2 caption:** *"Physiochemical composition of50 wild Punica granatum (Anardana) genotypes."* (7 traits: `TSS (°Brix)`, `Titratable Acidity (%)`, `pH`, `Total Sugars (%)`, `Reducing Sugars (%)`, `Non-reducing Sugars (%)`, `Crude Fiber (%)`; 350 cells, transcribed in `table2.csv`).
- **Table 3 caption:** *"Phytochemical composition of 50 wild Punica granatum (Anardana) genotypes."* (6 traits: `Total Phenolics (mg GAE/100 g)`, `Flavonoids (mg QE/100 g)`, `Anthocyanins (mg C3G/100 g)`, `Ascorbic Acid (mg/100 g)`, `Antioxidant Activity (%)`, `Crude Protein (%)`; 300 cells, transcribed in `table3.csv`).
- **Table 4 caption:** *"Mineral composition of 50 wild Punica granatum (Anardana) genotypes."* (9 traits: `Calcium (mg/100g)`, `Potassium (mg/100 g)`, `Magnesium (mg/100 g)`, `Sodium (mg/100 g)`, `Phosphorus (mg/100 g)`, `Iron (mg/100g)`, `Zinc (mg/100g)`, `Copper (mg/100g)`, `Manganese (mg/100g)`; 450 cells, transcribed in `table4.csv`).

The paper presents these tables as laboratory measurements of wild pomegranate fruits collected in 2024:

- **Methods ("Collection of plant material"):** *"A total of fifty wild genotypes of Punica granatum L. (locally referred to as Anardana) were systematically procured during the peak fruiting season of 2024 from three mountainous districts of the Jammu region, situated within the northwestern Himalayan belt of India."* and *"For each genotype, three biological replicates (individual fruits from the same tree) were collected, and all biochemical assays were performed in analytical triplicates to ensure data reliability."*
- **Methods ("Statistical analysis"):** *"All analyses were performed in triplicates, and data were expressed as mean ± standard deviation. One-way Analysis of Variance (ANOVA) was used to determine the significance of regional differences, followed by Tukey’s HSD post hoc test (p < 0.05)."* and *"Multivariate analyses such as Principal Component Analysis (PCA) and correlation plot were performed using R software (version 4.3.1) to evaluate relationships among genotypes and identify trait-based clustering patterns."*
- **Data availability:** *"No datasets were generated or analysed during the current study."* (Europe PMC XML `<notes>`; in the article PDF: *"There is no additional associated data with this article."*)

## Finding

Across Tables 2, 3, and 4, **1,099 of the 1,100** published mean values equal consecutive uniform random numbers from NumPy's legacy Mersenne Twister (`np.random.seed(42)`), with `np.random.seed(42)` reset independently at the start of each table:

```python
import numpy as np

# Table 2: Physiochemical composition (draws 0..349, 350/350 mean values reproduced)
np.random.seed(42)
tss                = np.round(np.random.uniform(10.4, 17.8, 50), 1)  # draws   0.. 49
titratable_acidity = np.round(np.random.uniform(0.86, 2.48, 50), 2)  # draws  50.. 99
ph                 = np.round(np.random.uniform(2.78, 4.15, 50), 2)  # draws 100..149
total_sugars       = np.round(np.random.uniform(6.9,  14.7, 50), 1)  # draws 150..199
reducing_sugars    = np.round(np.random.uniform(3.1,   9.4, 50), 1)  # draws 200..249
non_reducing_sug   = np.round(np.random.uniform(2.2,   6.5, 50), 1)  # draws 250..299
crude_fiber        = np.round(np.random.uniform(6.1,  11.5, 50), 1)  # draws 300..349

# Table 3: Phytochemical composition (draws 0..299, 299/300 mean values reproduced)
np.random.seed(42)
total_phenolics    = np.round(np.random.uniform(88.3, 275.6, 50), 1) # draws   0.. 49
flavonoids         = np.round(np.random.uniform(19.7,  82.4, 50), 1) # draws  50.. 99
anthocyanins       = np.round(np.random.uniform(11.2,  36.1, 50), 1) # draws 100..149
ascorbic_acid      = np.round(np.random.uniform(7.4,   22.1, 50), 1) # draws 150..199
antioxidant_act    = np.round(np.random.uniform(41.3,  79.8, 50), 1) # draws 200..249
crude_protein      = np.round(np.random.uniform(4.9,   10.3, 50), 1) # draws 250..299

# Table 4: Mineral composition (draws 0..449, 450/450 mean values reproduced)
np.random.seed(42)
calcium            = np.round(np.random.uniform(154.7, 208.0, 50), 1) # draws   0.. 49
potassium          = np.round(np.random.uniform(611.5, 792.0, 50), 1) # draws  50.. 99
magnesium          = np.round(np.random.uniform(97.6,  132.0, 50), 1) # draws 100..149
sodium             = np.round(np.random.uniform(18.5,   22.7, 50), 1) # draws 150..199
phosphorus         = np.round(np.random.uniform(122.1, 168.0, 50), 1) # draws 200..249
iron               = np.round(np.random.uniform(7.4,    10.5, 50), 1) # draws 250..299
zinc               = np.round(np.random.uniform(3.6,     4.3, 50), 1) # draws 300..349
copper             = np.round(np.random.uniform(0.7,     1.2, 50), 2) # draws 350..399
manganese          = np.round(np.random.uniform(0.3,     1.1, 50), 2) # draws 400..449
```

- **Distributions, ranges, and stream positions:** Every trait column in Tables 2, 3, and 4 is generated by `np.random.uniform(low, high, 50)` from `np.random.seed(42)` (`numpy_legacy:uniform`), advancing by 50 draws per column from left to right (`draws 0..349` in Table 2, `draws 0..299` in Table 3, and `draws 0..449` in Table 4), then rounded to 1 or 2 decimal places with trailing zeros after the decimal point omitted (`14.0` printed as `14`, `0.90` printed as `0.9`).
- **Single cell with a missing tenths digit:** In Table 3, row 23 (`Poonch-G3`), column `Crude Protein (%)` (stream draw 272), the generator produces `9.582191090328446`, which rounds to `9.6`. The published cell is printed as `9. ±0.28`—the only mean in any of the three tables with a trailing decimal point, consistent with the digit `6` of `9.6` being deleted before ` ±0.28`. All other **1,099 of 1,100** mean values across the three tables match the rounded generator output exactly.
- **No derived columns:** Although the Methods ("Sugar composition") state that *"Non-reducing sugars were calculated as the difference between total and reducing sugars (factor 0.95 correction)"*, the `Non-reducing Sugars (%)` column in Table 2 is not computed from `Total Sugars (%)` and `Reducing Sugars (%)`; instead, it is an independent 50-draw block (`draws 250..299`) from `np.random.uniform(2.2, 6.5, 50)`.
- **Language note:** The Methods state that PCA and correlation analyses were performed in R (version 4.3.1). Ordinary R calls (`set.seed(42); runif(50, low, high)`) do not produce these numbers because R's `set.seed()` scrambles the integer seed before populating `.Random.seed` and `runif()` consumes one 32-bit Mersenne Twister word per draw rather than combining two 32-bit words into a 53-bit double as NumPy's `RandomState(42).uniform()` does. `replay.R` reproduces the same 1,099 cells in base R by loading `init_genrand(42)` into `.Random.seed` and pairing 32-bit words into 53-bit doubles.
- **No simulation disclosure:** The paper does not mention simulation, synthetic data, or random-number generation anywhere in the text, captions, or footnotes.

Run `python replay.py` (or `Rscript replay.R`) to regenerate all three tables and write `compare.csv`. `replay.py` ends with:

```text
1099 of 1099 claimed mean values across Tables 2, 3, and 4 reproduced (350/350 in Table 2, 299/300 in Table 3, 450/450 in Table 4).
```

## Published vs generated values

The tables below show the first and last genotypes of each district (`Ramban-G1`–`G20`, `Poonch-G1`–`G15` including row 23 `Poonch-G3`, and `Rajouri-G1`–`G15`), comparing the published mean (`Pub`) with the rounded generator output (`Gen`). Every cell for all 50 rows of all three tables is in `compare.csv`.

### Table 2 (`table2.csv`)

<table>
  <thead>
    <tr>
      <th rowspan="2">Row</th>
      <th rowspan="2">Genotype</th>
      <th colspan="2">TSS (°Brix)<br><small><code>uniform(10.4, 17.8)</code>, draws 0–49</small></th>
      <th colspan="2">Titratable Acidity (%)<br><small><code>uniform(0.86, 2.48)</code>, draws 50–99</small></th>
      <th colspan="2">pH<br><small><code>uniform(2.78, 4.15)</code>, draws 100–149</small></th>
      <th colspan="2">Total Sugars (%)<br><small><code>uniform(6.9, 14.7)</code>, draws 150–199</small></th>
      <th colspan="2">Reducing Sugars (%)<br><small><code>uniform(3.1, 9.4)</code>, draws 200–249</small></th>
      <th colspan="2">Non-reducing Sugars (%)<br><small><code>uniform(2.2, 6.5)</code>, draws 250–299</small></th>
      <th colspan="2">Crude Fiber (%)<br><small><code>uniform(6.1, 11.5)</code>, draws 300–349</small></th>
    </tr>
    <tr>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
    </tr>
  </thead>
  <tbody>
    <tr><td>1</td><td>Ramban-G1</td><td>13.2</td><td>13.2</td><td>2.43</td><td>2.43</td><td>2.82</td><td>2.82</td><td>14</td><td>14</td><td>7.1</td><td>7.1</td><td>3.5</td><td>3.5</td><td>6.4</td><td>6.4</td></tr>
    <tr><td>2</td><td>Ramban-G2</td><td>17.4</td><td>17.4</td><td>2.12</td><td>2.12</td><td>3.65</td><td>3.65</td><td>8.8</td><td>8.8</td><td>3.6</td><td>3.6</td><td>3.9</td><td>3.9</td><td>9</td><td>9</td></tr>
    <tr><td>20</td><td>Ramban-G20</td><td>12.6</td><td>12.6</td><td>2.46</td><td>2.46</td><td>3.52</td><td>3.52</td><td>11.5</td><td>11.5</td><td>8.5</td><td>8.5</td><td>3.5</td><td>3.5</td><td>7.5</td><td>7.5</td></tr>
    <tr><td colspan="16" align="center">…</td></tr>
    <tr><td>21</td><td>Poonch-G1</td><td>14.9</td><td>14.9</td><td>2.11</td><td>2.11</td><td>3.89</td><td>3.89</td><td>12.2</td><td>12.2</td><td>7.2</td><td>7.2</td><td>5.7</td><td>5.7</td><td>9.1</td><td>9.1</td></tr>
    <tr><td>22</td><td>Poonch-G2</td><td>11.4</td><td>11.4</td><td>1.18</td><td>1.18</td><td>4.01</td><td>4.01</td><td>7</td><td>7</td><td>6.7</td><td>6.7</td><td>5.7</td><td>5.7</td><td>10</td><td>10</td></tr>
    <tr><td>23</td><td>Poonch-G3</td><td>12.6</td><td>12.6</td><td>0.87</td><td>0.87</td><td>3.22</td><td>3.22</td><td>10.9</td><td>10.9</td><td>3.7</td><td>3.7</td><td>5.9</td><td>5.9</td><td>9.7</td><td>9.7</td></tr>
    <tr><td>35</td><td>Poonch-G15</td><td>17.5</td><td>17.5</td><td>1.36</td><td>1.36</td><td>4.07</td><td>4.07</td><td>8.9</td><td>8.9</td><td>4.3</td><td>4.3</td><td>4.7</td><td>4.7</td><td>6.3</td><td>6.3</td></tr>
    <tr><td colspan="16" align="center">…</td></tr>
    <tr><td>36</td><td>Rajouri-G1</td><td>16.4</td><td>16.4</td><td>1.39</td><td>1.39</td><td>3.22</td><td>3.22</td><td>12</td><td>12</td><td>7.7</td><td>7.7</td><td>2.4</td><td>2.4</td><td>6.3</td><td>6.3</td></tr>
    <tr><td>37</td><td>Rajouri-G2</td><td>12.7</td><td>12.7</td><td>2.04</td><td>2.04</td><td>3.49</td><td>3.49</td><td>13.3</td><td>13.3</td><td>4.9</td><td>4.9</td><td>4.2</td><td>4.2</td><td>10.7</td><td>10.7</td></tr>
    <tr><td>49</td><td>Rajouri-G14</td><td>14.4</td><td>14.4</td><td>0.9</td><td>0.9</td><td>2.85</td><td>2.85</td><td>13.8</td><td>13.8</td><td>9.2</td><td>9.2</td><td>4.9</td><td>4.9</td><td>8.1</td><td>8.1</td></tr>
    <tr><td>50</td><td>Rajouri-G15</td><td>11.8</td><td>11.8</td><td>1.03</td><td>1.03</td><td>3.16</td><td>3.16</td><td>13</td><td>13</td><td>8.5</td><td>8.5</td><td>2.6</td><td>2.6</td><td>9.5</td><td>9.5</td></tr>
  </tbody>
</table>

### Table 3 (`table3.csv`)

<table>
  <thead>
    <tr>
      <th rowspan="2">Row</th>
      <th rowspan="2">Genotype</th>
      <th colspan="2">Total Phenolics (mg GAE/100 g)<br><small><code>uniform(88.3, 275.6)</code>, draws 0–49</small></th>
      <th colspan="2">Flavonoids (mg QE/100 g)<br><small><code>uniform(19.7, 82.4)</code>, draws 50–99</small></th>
      <th colspan="2">Anthocyanins (mg C3G/100 g)<br><small><code>uniform(11.2, 36.1)</code>, draws 100–149</small></th>
      <th colspan="2">Ascorbic Acid (mg/100 g)<br><small><code>uniform(7.4, 22.1)</code>, draws 150–199</small></th>
      <th colspan="2">Antioxidant Activity (%)<br><small><code>uniform(41.3, 79.8)</code>, draws 200–249</small></th>
      <th colspan="2">Crude Protein (%)<br><small><code>uniform(4.9, 10.3)</code>, draws 250–299</small></th>
    </tr>
    <tr>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
    </tr>
  </thead>
  <tbody>
    <tr><td>1</td><td>Ramban-G1</td><td>158.5</td><td>158.5</td><td>80.5</td><td>80.5</td><td>12</td><td>12</td><td>20.8</td><td>20.8</td><td>66</td><td>66</td><td>6.5</td><td>6.5</td></tr>
    <tr><td>2</td><td>Ramban-G2</td><td>266.4</td><td>266.4</td><td>68.3</td><td>68.3</td><td>27</td><td>27</td><td>10.9</td><td>10.9</td><td>44.5</td><td>44.5</td><td>7</td><td>7</td></tr>
    <tr><td>20</td><td>Ramban-G20</td><td>142.8</td><td>142.8</td><td>81.6</td><td>81.6</td><td>24.6</td><td>24.6</td><td>16.1</td><td>16.1</td><td>74</td><td>74</td><td>6.5</td><td>6.5</td></tr>
    <tr><td colspan="14" align="center">…</td></tr>
    <tr><td>21</td><td>Poonch-G1</td><td>202.9</td><td>202.9</td><td>68.1</td><td>68.1</td><td>31.3</td><td>31.3</td><td>17.4</td><td>17.4</td><td>66.6</td><td>66.6</td><td>9.3</td><td>9.3</td></tr>
    <tr><td>22</td><td>Poonch-G2</td><td>114.4</td><td>114.4</td><td>32.2</td><td>32.2</td><td>33.5</td><td>33.5</td><td>7.6</td><td>7.6</td><td>63.2</td><td>63.2</td><td>9.3</td><td>9.3</td></tr>
    <tr><td>23</td><td>Poonch-G3</td><td>143</td><td>143</td><td>20</td><td>20</td><td>19.1</td><td>19.1</td><td>14.9</td><td>14.9</td><td>44.9</td><td>44.9</td><td><b>9.</b></td><td><b>9.6</b></td></tr>
    <tr><td>35</td><td>Poonch-G15</td><td>269.2</td><td>269.2</td><td>39.2</td><td>39.2</td><td>34.7</td><td>34.7</td><td>11.2</td><td>11.2</td><td>48.8</td><td>48.8</td><td>8</td><td>8</td></tr>
    <tr><td colspan="14" align="center">…</td></tr>
    <tr><td>36</td><td>Rajouri-G1</td><td>239.7</td><td>239.7</td><td>40.1</td><td>40.1</td><td>19.2</td><td>19.2</td><td>17.1</td><td>17.1</td><td>69.1</td><td>69.1</td><td>5.1</td><td>5.1</td></tr>
    <tr><td>37</td><td>Rajouri-G2</td><td>145.4</td><td>145.4</td><td>65.4</td><td>65.4</td><td>24.1</td><td>24.1</td><td>19.4</td><td>19.4</td><td>52.1</td><td>52.1</td><td>7.4</td><td>7.4</td></tr>
    <tr><td>49</td><td>Rajouri-G14</td><td>190.7</td><td>190.7</td><td>21.3</td><td>21.3</td><td>12.5</td><td>12.5</td><td>20.4</td><td>20.4</td><td>78.4</td><td>78.4</td><td>8.3</td><td>8.3</td></tr>
    <tr><td>50</td><td>Rajouri-G15</td><td>122.9</td><td>122.9</td><td>26.5</td><td>26.5</td><td>18.1</td><td>18.1</td><td>18.9</td><td>18.9</td><td>74.1</td><td>74.1</td><td>5.4</td><td>5.4</td></tr>
  </tbody>
</table>

### Table 4 (`table4.csv`)

<table>
  <thead>
    <tr>
      <th rowspan="2">Row</th>
      <th rowspan="2">Genotype</th>
      <th colspan="2">Calcium (mg/100g)<br><small><code>uniform(154.7, 208.0)</code>, draws 0–49</small></th>
      <th colspan="2">Potassium (mg/100 g)<br><small><code>uniform(611.5, 792.0)</code>, draws 50–99</small></th>
      <th colspan="2">Magnesium (mg/100 g)<br><small><code>uniform(97.6, 132.0)</code>, draws 100–149</small></th>
      <th colspan="2">Sodium (mg/100 g)<br><small><code>uniform(18.5, 22.7)</code>, draws 150–199</small></th>
      <th colspan="2">Phosphorus (mg/100 g)<br><small><code>uniform(122.1, 168.0)</code>, draws 200–249</small></th>
      <th colspan="2">Iron (mg/100g)<br><small><code>uniform(7.4, 10.5)</code>, draws 250–299</small></th>
      <th colspan="2">Zinc (mg/100g)<br><small><code>uniform(3.6, 4.3)</code>, draws 300–349</small></th>
      <th colspan="2">Copper (mg/100g)<br><small><code>uniform(0.7, 1.2)</code>, draws 350–399</small></th>
      <th colspan="2">Manganese (mg/100g)<br><small><code>uniform(0.3, 1.1)</code>, draws 400–449</small></th>
    </tr>
    <tr>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
      <th>Pub</th><th>Gen</th>
    </tr>
  </thead>
  <tbody>
    <tr><td>1</td><td>Ramban-G1</td><td>174.7</td><td>174.7</td><td>786.5</td><td>786.5</td><td>98.7</td><td>98.7</td><td>22.3</td><td>22.3</td><td>151.6</td><td>151.6</td><td>8.3</td><td>8.3</td><td>3.6</td><td>3.6</td><td>0.95</td><td>0.95</td><td>0.38</td><td>0.38</td></tr>
    <tr><td>2</td><td>Ramban-G2</td><td>205.4</td><td>205.4</td><td>751.4</td><td>751.4</td><td>119.5</td><td>119.5</td><td>19.5</td><td>19.5</td><td>126</td><td>126</td><td>8.6</td><td>8.6</td><td>4</td><td>4</td><td>1.13</td><td>1.13</td><td>1.02</td><td>1.02</td></tr>
    <tr><td>20</td><td>Ramban-G20</td><td>170.2</td><td>170.2</td><td>789.6</td><td>789.6</td><td>116.2</td><td>116.2</td><td>21</td><td>21</td><td>161.1</td><td>161.1</td><td>8.3</td><td>8.3</td><td>3.8</td><td>3.8</td><td>0.73</td><td>0.73</td><td>0.9</td><td>0.9</td></tr>
    <tr><td colspan="20" align="center">…</td></tr>
    <tr><td>21</td><td>Poonch-G1</td><td>187.3</td><td>187.3</td><td>750.9</td><td>750.9</td><td>125.4</td><td>125.4</td><td>21.3</td><td>21.3</td><td>152.3</td><td>152.3</td><td>9.9</td><td>9.9</td><td>4</td><td>4</td><td>0.75</td><td>0.75</td><td>0.93</td><td>0.93</td></tr>
    <tr><td>22</td><td>Poonch-G2</td><td>162.1</td><td>162.1</td><td>647.4</td><td>647.4</td><td>128.4</td><td>128.4</td><td>18.6</td><td>18.6</td><td>148.2</td><td>148.2</td><td>9.9</td><td>9.9</td><td>4.1</td><td>4.1</td><td>0.71</td><td>0.71</td><td>0.93</td><td>0.93</td></tr>
    <tr><td>23</td><td>Poonch-G3</td><td>170.3</td><td>170.3</td><td>612.5</td><td>612.5</td><td>108.5</td><td>108.5</td><td>20.7</td><td>20.7</td><td>126.4</td><td>126.4</td><td>10.1</td><td>10.1</td><td>4.1</td><td>4.1</td><td>0.75</td><td>0.75</td><td>0.37</td><td>0.37</td></tr>
    <tr><td>35</td><td>Poonch-G15</td><td>206.2</td><td>206.2</td><td>667.6</td><td>667.6</td><td>130</td><td>130</td><td>19.6</td><td>19.6</td><td>131.1</td><td>131.1</td><td>9.2</td><td>9.2</td><td>3.6</td><td>3.6</td><td>1.07</td><td>1.07</td><td>0.37</td><td>0.37</td></tr>
    <tr><td colspan="20" align="center">…</td></tr>
    <tr><td>36</td><td>Rajouri-G1</td><td>197.8</td><td>197.8</td><td>670.2</td><td>670.2</td><td>108.7</td><td>108.7</td><td>21.3</td><td>21.3</td><td>155.3</td><td>155.3</td><td>7.5</td><td>7.5</td><td>3.6</td><td>3.6</td><td>1.1</td><td>1.1</td><td>0.86</td><td>0.86</td></tr>
    <tr><td>37</td><td>Rajouri-G2</td><td>170.9</td><td>170.9</td><td>743.2</td><td>743.2</td><td>115.4</td><td>115.4</td><td>21.9</td><td>21.9</td><td>135</td><td>135</td><td>8.8</td><td>8.8</td><td>4.2</td><td>4.2</td><td>0.84</td><td>0.84</td><td>0.36</td><td>0.36</td></tr>
    <tr><td>49</td><td>Rajouri-G14</td><td>183.8</td><td>183.8</td><td>616.1</td><td>616.1</td><td>99.4</td><td>99.4</td><td>22.2</td><td>22.2</td><td>166.3</td><td>166.3</td><td>9.3</td><td>9.3</td><td>3.9</td><td>3.9</td><td>1.08</td><td>1.08</td><td>0.6</td><td>0.6</td></tr>
    <tr><td>50</td><td>Rajouri-G15</td><td>164.6</td><td>164.6</td><td>631</td><td>631</td><td>107.2</td><td>107.2</td><td>21.8</td><td>21.8</td><td>161.3</td><td>161.3</td><td>7.7</td><td>7.7</td><td>4</td><td>4</td><td>1.08</td><td>1.08</td><td>0.37</td><td>0.37</td></tr>
  </tbody>
</table>

## Supporting observations

`python checks.py` runs five self-contained consistency checks on the published tables and text without invoking a random-number generator:

1. **Near-unit Pearson correlation ($r \ge 0.9911$) between same-position columns across Tables 2, 3, and 4:**
   Because `np.random.seed(42)` is reset at the start of each table, column $k$ of Table 2, column $k$ of Table 3, and column $k$ of Table 4 are linear rescalings of the same 50 uniform draws (`draws 50*(k-1)..50*k-1`), differing only by rounding to 1 or 2 decimal places. Across all 19 same-position column pairs in columns $k = 1\ldots 7$:
   - Column 1 (`TSS`, `Total Phenolics`, `Calcium`): $r = 0.99989$ to $1.00000$; every trait reaches its minimum in `Ramban-G11` (`10.6`, `92.2`, `155.8`) and its maximum in `Ramban-G12` (`17.6`, `270`, `206.4`).
   - Column 2 (`Titratable Acidity`, `Flavonoids`, `Potassium`): $r = 0.99998$ to $1.00000$; every trait reaches its minimum in `Poonch-G3` (`0.87`, `20`, `612.5`) and its maximum in `Ramban-G20` (`2.46`, `81.6`, `789.6`).
   - Column 3 (`pH`, `Anthocyanins`, `Magnesium`): $r = 0.99997$ to $0.99999$; every trait reaches its minimum in `Poonch-G9` (`2.79`, `11.4`, `97.8`) and its maximum in `Rajouri-G5` (`4.11`, `35.4`, `131`).
   - Column 4 (`Total Sugars`, `Ascorbic Acid`, `Sodium`): $r = 0.99956$ to $0.99992$; every trait reaches its minimum in `Poonch-G2` (`7`, `7.6`, `18.6`) and its maximum in `Ramban-G5` (`14.6`, `21.9`, `22.6`).
   - Column 5 (`Reducing Sugars`, `Antioxidant Activity`, `Phosphorus`): $r = 0.99988$ to $1.00000$; every trait reaches its minimum in `Ramban-G9` (`3.1`, `41.5`, `122.3`) and its maximum in `Poonch-G7` (`9.2`, `78.8`, `166.8`).
   - Column 6 (`Non-reducing Sugars`, `Crude Protein`, `Iron`): $r = 0.99798$ to $0.99920$ across all 50 rows ($r = 0.99945$ to $0.99959$ when row 23 `Poonch-G3` `9.` is excluded or restored to `9.6`); every trait reaches its minimum in `Rajouri-G6` (`2.3`, `5.1`, `7.5`) and its maximum in `Ramban-G12` (`6.5`, `10.2`, `10.5`).
   - Column 7 (`Crude Fiber`, `Zinc`): $r = 0.99107$; both reach their minima in `Ramban-G13` and `Poonch-G13` (`6.2`, `3.6`) and their maxima in `Ramban-G6` (`11.4`, `4.3`).

2. **Non-reducing sugars in Table 2 do not follow the Methods formula:**
   The Methods ("Sugar composition") state: *"Non-reducing sugars were calculated as the difference between total and reducing sugars (factor 0.95 correction)."* In Table 2, `Non-reducing Sugars (%)` differs from `round((Total Sugars - Reducing Sugars) * 0.95, 1)` in **48 of 50** rows (and differs from `Total Sugars - Reducing Sugars` in **50 of 50** rows), by an average of `2.29` percentage points and up to `6.00` percentage points. In **24 of 50** genotypes (`48%`), `Reducing Sugars + Non-reducing Sugars` exceeds `Total Sugars`; in row 41 (`Rajouri-G6`), `Reducing Sugars` (`9.0%`) exceeds `Total Sugars` (`7.6%`) on its own while `Non-reducing Sugars` is reported as `2.3%`.

3. **Summary statistics, ANOVA tests, correlations, and PCA in Figures 2–10 and the Results text do not match Tables 2–4:**
   - **Means ± SD in Figures 2, 4, and 6 (0 of 17 match):** None of the 17 trait means ± SDs displayed in Figures 2, 4, and 6 match the 50-genotype means ± SDs of Tables 2–4. For **7 of the 17** traits, the figure's mean lies outside the entire 50-genotype `[min, max]` range of the corresponding table: `Titratable Acidity` (`0.47 ± 0.14%` in Figure 2 vs. Table 2 range `0.87–2.46%`, mean `1.66 ± 0.50%`), `pH` (`5.02 ± 0.25` vs. Table 2 range `2.79–4.11`, mean `3.44 ± 0.41`), `Crude Fiber` (`4.18 ± 0.87%` vs. Table 2 range `6.2–11.4%`, mean `8.57 ± 1.50%`), `Anthocyanins` (`9.12 ± 5.67` vs. Table 3 range `11.4–35.4`, mean `23.10 ± 7.41`), `Potassium` (`427.92 ± 48.28` vs. Table 4 range `612.5–789.6`, mean `700.75 ± 55.38`), `Calcium` (`26.34 ± 6.83` vs. Table 4 range `155.8–206.4`, mean `178.47 ± 15.40`), and `Magnesium` (`77.57 ± 13.72` vs. Table 4 range `97.8–131`, mean `114.05 ± 10.23`).
   - **Ranges quoted in Results prose:** In the Results text ("Physicochemical characteristics" and "Phytochemical and antioxidant profiles"), the overview paragraphs quote overall ranges that differ from both Tables 2–3 and Figures 2–5 (`TSS` `11.2 to 16.8 °Brix` vs. Table 2 `10.6 to 17.6`; `Titratable Acidity` `1.2% to 2.8%` vs. Table 2 `0.87 to 2.46%`; `Total Sugars` `7.5% to 13.4%` vs. Table 2 `7 to 14.6%`; `Reducing Sugars` `4.8% to 9.6%` vs. Table 2 `3.1 to 9.2%`; `Total Phenolics` `142.5 to 268.4` vs. Table 3 `92.2 to 270`; `Flavonoids` `38.2 to 74.6` vs. Table 3 `20 to 81.6`; `Anthocyanins` `18.5 to 42.3` vs. Table 3 `11.4 to 35.4`; `Ascorbic Acid` `12.4 to 28.9` vs. Table 3 `7.6 to 21.9`; `Antioxidant Activity` `58.2% to 86.7%` vs. Table 3 `41.5 to 78.8%`), while the next paragraphs in the same sections quote genotype-specific minima and maxima that match Tables 2–4.
   - **One-way ANOVA in Figures 3, 5, and 7:** In a one-way ANOVA across the three districts (`Ramban` $n=20$, `Poonch` $n=15$, `Rajouri` $n=15$) computed on Tables 2–4, **19 of the 22** columns have $p > 0.17$ (only the three Column 6 traits—`Non-reducing Sugars`, `Crude Protein`, and `Iron`—have $p \in [0.019, 0.024]$), and same-position columns across tables have nearly identical $F_{2,47}$ statistics (`F ≈ 0.05–0.06` for Column 1, `F ≈ 0.24` for Column 2, `F ≈ 0.22–0.23` for Column 3, `F ≈ 1.37–1.39` for Column 4, `F ≈ 1.22–1.23` for Column 5). None of the 17 `(F, p)` pairs printed on Figures 3, 5, and 7 match the tables' ANOVAs, and the printed `(F, p)` pairs are internally inconsistent under any degrees of freedom (for example, `F = 1.98, p = 0.377` for `TSS` in Figure 3 vs. `F = 1.98, p = 0.0177` for `Crude Protein` in Figure 5, or `F = 3.05, p = 0.369` for `Total Sugars` vs. `F = 2.66, p = 0.00297` for `Crude Fiber` in Figure 3).
   - **Pearson correlations in Figure 8 vs. Results text vs. Tables 2–4:** The Results text ("Correlation analysis among traits") states four correlations—`Total Sugars` vs. `Reducing Sugars` ($r = 0.84$), `Total Phenolics` vs. `Flavonoids` ($r = 0.83$), `Anthocyanins` vs. `Flavonoids` ($r = 0.73$), and `Titratable Acidity` vs. `pH` ($r = -0.66$)—none of which match either the numbers printed inside Figure 8 (`+0.14`, `+0.07`, `+0.19`, `-0.06`) or the correlations of Tables 2–3 (`+0.2807`, `+0.0622`, `-0.1108`, `-0.1123`). Conversely, the 19 cross-table pairs that have $r \ge 0.9911$ in Tables 2–4 appear near zero (`-0.23` to `+0.14`) in Figure 8.
   - **PCA in Figures 9–10 vs. Clustered Heatmap in Figure 11:** Because the 22 columns of Tables 2–4 are rescalings of only 9 distinct 50-draw blocks (`draws 0..449`), the standardized 50 × 22 matrix of Tables 2–4 has numerical rank 9: its first 9 principal components explain **99.96%** of total variance (`PC1 = 23.69%`, `PC2 = 15.41%`, `PC3 = 14.58%`, `PC4 = 12.94%`, `PC5 = 11.55%`, `PC6 = 9.18%`, `PC7 = 5.76%`, `PC8 = 3.70%`, `PC9 = 3.16%`, and `PC10 = 0.03%`). In contrast, Figures 9 and 10 report `PC1 = 10.6%`, `PC2 = 9.8%`, `PC3 = 7.5%`, `PC4 = 7.2%`, `PC5 = 6.9%`, `PC6 = 6.8%`, `PC7 = 6.4%`, `PC8 = 5.7%`, `PC9 = 5.2%`, `PC10 = 4.9%` (`66.1%` across PC1–PC9). Only **Figure 11** ("Clustered Heatmap of Anardana Genotypes") is plotted from Tables 2–4: its dendrogram groups the 22 traits into the 7 same-index clades with identical standardized color strips across each clade.

4. **Trailing-zero stripping in means and formatting anomalies in standard deviations:**
   - Across all 1,100 cells of Tables 2–4, **113** rounded generator draws end in `.0` or `.x0`/`.00`, and all **113** have their trailing zero stripped in the published mean (`0 of 1,100` published means end in a trailing zero after the decimal point). By contrast, **27 of 1,100** published SD values retain a trailing zero after the decimal point (such as `0.10` or `0.20`).
   - Alongside row 23 of Table 3 (`Poonch-G3` `Crude Protein (%)`: `9. ±0.28`), **19 cells** across Tables 2–4 have malformed SDs or separators: `10.3v0.12` (`Ramban-G7` `Iron`, where `v` replaces `±`), `3.74±0.0.13` (`Rajouri-G3` `pH`), `8.3±0.041` (`Poonch-G6` `Total Sugars`), `4.7 ± 0.654` (`Rajouri-G5` `Non-reducing Sugars`), `8.8±0.033` (`Rajouri-G6` `Ascorbic Acid`), `0.6 ± 0.005` (`Rajouri-G9` `Manganese`), and 13 cells missing the decimal point in the SD (`11.6 ± 013`, `2.11 ± 24`, `2.11 ± 024`, `3.9 ± 98`, `21.6 ± 041`, `14.6 ± 041`, `12.1 ± 028`, `11.2 ± 10`, `75.6 ± 92`, `69.1 ± 78`, `633.1 ± 012`, `21.9 ± 25`, `156.4 ± 21`).
   - Across all 1,100 SDs, the 12 most frequent two-digit mantissas (`0.25`, `0.85`, `0.21`, `0.41`, `0.74`, `0.52`, `0.15`, `0.36`, `0.12`, `0.28`, `0.22`, `0.96`) account for **588 of 1,100** cells (`53.5%`, vs. `13.3%` expected under a uniform distribution over 90 two-digit pairs).

5. **Table 1 elevation intervals vs. Methods collection ranges:**
   The Methods ("Collection of plant material") state that genotypes were collected across `1100–2100 m` in Ramban, `1200–1800 m` in Poonch, and `900–1600 m` in Rajouri. In Table 1, all 20 Ramban genotypes lie between `1156 m` and `1182 m` (a `26 m` span taking only 5 distinct values, with `0 of 20` above `1182 m`), **7 of 15** Poonch genotypes lie below `1200 m` (`970–1135 m`), and **6 of 15** Rajouri genotypes lie outside `900–1600 m` (`702 m` and `812 m` below `900 m`; `1651–1671 m` above `1600 m`).

## Not explained

- **The 1,100 standard deviation values in Tables 2–4:** Screening all 22 SD columns with `rngdetect` (`--gpu --deep`) found no match to an indexed random-number generator. As noted in Observation 4, 53.5% of the 1,100 SD cells consist of 12 repeated two-digit numbers and 19 cells contain typographical errors (`± 013`, `± 0.0.13`, `v0.12`), which is consistent with manual entry or editing.
- **Table 1 coordinates and elevations, and Figures 2–10:** Screening the numeric columns of Table 1 and the point coordinates extracted from Figure 10 (`PCA Biplot`) with `rngdetect` found no match to an indexed generator. Because Figures 2–10 disagree with Tables 2–4 (while Figure 11 is plotted from Tables 2–4), Figures 2–10 appear to have been produced from a different source or script than the one that generated Tables 2–4 and Figure 11.

## Open checks

- Whether raw laboratory notebooks, instrument exports, or analysis scripts exist that clarify how the `np.random.seed(42)` uniform draws entered Tables 2, 3, and 4 and why Figures 2–10 report different distributions and test statistics.

## Status

- Found with `rngdetect` version 0.1.0 (Europe PMC table screen, 2026-11-08).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as data or results exactly from a standard random-number generator with a well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language), so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this write-up were prepared with AI assistance (Gemini 4 Argon, Google Antigravity); `replay.py` fails unless every published cell is reproduced.

**Reading it.** A reproduced column shows that the published numbers equal a generator's output. It does not show how they got there. There can be innocent explanations, such as a placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The sections above state what the paper says about the values and what is still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | Table 2, column 'TSS (°Brix)' | `np.random.seed(42)`, then `10.4 + 7.4 * np.random.random_sample(50)` | `rng(42)`, then `10.4 + 7.4 * rand(50, 1)` | 0–49 | 50 of 50 |
| F1B2 | Table 2, column 'Titratable Acidity (%)' | `np.random.seed(42)`, then `0.86 + 1.62 * np.random.random_sample(100)` | `rng(42)`, then `0.86 + 1.62 * rand(100, 1)` | 50–99 | 50 of 50 |
| F1B3 | Table 2, column 'pH' | `np.random.seed(42)`, then `2.78 + 1.37 * np.random.random_sample(150)` | `rng(42)`, then `2.78 + 1.37 * rand(150, 1)` | 100–149 | 50 of 50 |
| F1B4 | Table 2, column 'Total Sugars (%)' | `np.random.seed(42)`, then `6.9 + 7.8 * np.random.random_sample(200)` | `rng(42)`, then `6.9 + 7.8 * rand(200, 1)` | 150–199 | 50 of 50 |
| F1B5 | Table 2, column 'Reducing Sugars (%)' | `np.random.seed(42)`, then `3.1 + 6.3 * np.random.random_sample(250)` | `rng(42)`, then `3.1 + 6.3 * rand(250, 1)` | 200–249 | 50 of 50 |
| F1B6 | Table 2, column 'Non-reducing Sugars (%)' | `np.random.seed(42)`, then `2.2 + 4.3 * np.random.random_sample(300)` | `rng(42)`, then `2.2 + 4.3 * rand(300, 1)` | 250–299 | 50 of 50 |
| F1B7 | Table 2, column 'Crude Fiber (%)' | `np.random.seed(42)`, then `6.1 + 5.4 * np.random.random_sample(350)` | `rng(42)`, then `6.1 + 5.4 * rand(350, 1)` | 300–349 | 50 of 50 |
| F2B1 | Table 3, column 'Total Phenolics (mg GAE/100 g)' | `np.random.seed(42)`, then `88.3 + 187.3 * np.random.random_sample(50)` | `rng(42)`, then `88.3 + 187.3 * rand(50, 1)` | 0–49 | 50 of 50 |
| F2B2 | Table 3, column 'Flavonoids (mg QE/100 g)' | `np.random.seed(42)`, then `19.7 + 62.7 * np.random.random_sample(100)` | `rng(42)`, then `19.7 + 62.7 * rand(100, 1)` | 50–99 | 50 of 50 |
| F2B3 | Table 3, column 'Anthocyanins (mg C3G/100 g)' | `np.random.seed(42)`, then `11.2 + 24.9 * np.random.random_sample(150)` | `rng(42)`, then `11.2 + 24.9 * rand(150, 1)` | 100–149 | 50 of 50 |
| F2B4 | Table 3, column 'Ascorbic Acid (mg/100 g)' | `np.random.seed(42)`, then `7.4 + 14.7 * np.random.random_sample(200)` | `rng(42)`, then `7.4 + 14.7 * rand(200, 1)` | 150–199 | 50 of 50 |
| F2B5 | Table 3, column 'Antioxidant Activity (%)' | `np.random.seed(42)`, then `41.3 + 38.5 * np.random.random_sample(250)` | `rng(42)`, then `41.3 + 38.5 * rand(250, 1)` | 200–249 | 50 of 50 |
| F2B6 | Table 3, column 'Crude Protein (%)' | `np.random.seed(42)`, then `4.9 + 5.4 * np.random.random_sample(300)` | `rng(42)`, then `4.9 + 5.4 * rand(300, 1)` | 273–299 | 27 of 27 |
| F2B7 | Table 3, column 'Crude Protein (%)' | `np.random.seed(42)`, then `4.9 + 5.4 * np.random.random_sample(272)` | `rng(42)`, then `4.9 + 5.4 * rand(272, 1)` | 250–271 | 22 of 22 |
| F3B1 | Table 4, column 'Calcium (mg/100g)' | `np.random.seed(42)`, then `154.7 + 53.3 * np.random.random_sample(50)` | `rng(42)`, then `154.7 + 53.3 * rand(50, 1)` | 0–49 | 50 of 50 |
| F3B2 | Table 4, column 'Potassium (mg/100 g)' | `np.random.seed(42)`, then `611.5 + 180.5 * np.random.random_sample(100)` | `rng(42)`, then `611.5 + 180.5 * rand(100, 1)` | 50–99 | 50 of 50 |
| F3B3 | Table 4, column 'Magnesium (mg/100 g)' | `np.random.seed(42)`, then `97.6 + 34.4 * np.random.random_sample(150)` | `rng(42)`, then `97.6 + 34.4 * rand(150, 1)` | 100–149 | 50 of 50 |
| F3B4 | Table 4, column 'Sodium (mg/100 g)' | `np.random.seed(42)`, then `18.5 + 4.2 * np.random.random_sample(200)` | `rng(42)`, then `18.5 + 4.2 * rand(200, 1)` | 150–199 | 50 of 50 |
| F3B5 | Table 4, column 'Phosphorus (mg/100 g)' | `np.random.seed(42)`, then `122.1 + 45.9 * np.random.random_sample(250)` | `rng(42)`, then `122.1 + 45.9 * rand(250, 1)` | 200–249 | 50 of 50 |
| F3B6 | Table 4, column 'Iron (mg/100g)' | `np.random.seed(42)`, then `7.4 + 3.1 * np.random.random_sample(300)` | `rng(42)`, then `7.4 + 3.1 * rand(300, 1)` | 250–299 | 50 of 50 |
| F3B7 | Table 4, column 'Zinc (mg/100g)' | `np.random.seed(42)`, then `3.6 + 0.7 * np.random.random_sample(350)` | `rng(42)`, then `3.6 + 0.7 * rand(350, 1)` | 300–349 | 50 of 50 |
| F3B8 | Table 4, column 'Copper (mg/100g)' | `np.random.seed(42)`, then `0.7 + 0.5 * np.random.random_sample(400)` | `rng(42)`, then `0.7 + 0.5 * rand(400, 1)` | 350–399 | 50 of 50 |
| F3B9 | Table 4, column 'Manganese (mg/100g)' | `np.random.seed(42)`, then `0.3 + 0.8 * np.random.random_sample(450)` | `rng(42)`, then `0.3 + 0.8 * rand(450, 1)` | 400–449 | 50 of 50 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **MATLAB.** `rng(seed); rand` gives the same stream as NumPy's `RandomState(seed).random_sample`;
  `rng('default')` is seed 5489. `replay.m` runs in MATLAB and in GNU Octave (Octave loads the
  MT19937 state file).
<!-- rngdetect-kit:end -->

## Files

| File | Description |
|---|---|
| `README.md` | This report |
| `table2.csv` | Published Table 2 (*Physiochemical composition of 50 wild Punica granatum genotypes*, 50 rows × 7 traits) transcribed from the Europe PMC XML |
| `table3.csv` | Published Table 3 (*Phytochemical composition of 50 wild Punica granatum genotypes*, 50 rows × 6 traits) transcribed from the Europe PMC XML |
| `table4.csv` | Published Table 4 (*Mineral composition of 50 wild Punica granatum genotypes*, 50 rows × 9 traits) transcribed from the Europe PMC XML |
| `replay.py` | Regenerates all 22 columns across Tables 2, 3, and 4 using `np.random.seed(42)` in plain NumPy, verifies all 1,099 claimed mean values, and writes `compare.csv` |
| `replay.R` | Reproduces the same 1,099 mean values in base R by loading NumPy's `init_genrand(42)` state into `.Random.seed` |
| `checks.py` | Self-contained consistency checks on cross-table correlations, the non-reducing sugars formula, Figures 2–10 vs. Tables 2–4, SD formatting patterns, and Table 1 elevations |
| `compare.csv` | Cell-by-cell comparison (`table,row,Genotype,column,published,generated,diff`) written by `replay.py` |
| `requirements.txt` | Python dependencies (`numpy`, `scipy`) |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.m` (MATLAB/Octave), and the `compare.csv` they write |

## Run

```bash
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && octave --no-gui --quiet replay.m
```

**Funding stated** (Funding). "This work was supported by the Deanship of Scientific Research, Vice Presidency for Graduate Studies and Scientific Research, King Faisal University, Saudi Arabia [Grant No. KFU261228]."

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.
