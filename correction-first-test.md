# Correction of the first test

29 December 2026

At 8 of the 67 locations, one of the neighbours was the tested station itself. This was found after the first test, during the work on the second one. No answer to a pass mark changes.

## What went wrong

NOAA lists the stations of its reference network (USCRN) a second time in the hourly data set GHCNh, under the letters USW and the station's WBAN number. The selection of neighbours left out every station closer than 1 km to a USCRN station. This did not catch the second listing, because the two NOAA lists give positions that differ by 1.0 to 1.3 km.

| Tested station | Its second listing, used as a neighbour |
| --- | --- |
| CA_Fallbrook_5_NE | USW00053151 |
| CA_Santa_Barbara_11_W | USW00053152 |
| CA_Yosemite_Village_12_W | USW00053150 |
| GA_Brunswick_23_S | USW00063856 |
| MT_Dillon_18_WSW | USW00004137 |
| PA_Avondale_2_N | USW00003761 |
| SD_Pierre_24_S | USW00094085 |
| TX_Palestine_6_WNW | USW00053968 |

## Effect on the result

The official result stays as it is. The second column is the same calculation without the eight copies.

| Mark | Question | Official result | Without the copies | Met |
| --- | --- | --- | --- | --- |
| 1 | Are wrong decisions rare? | 1.2% (0.8 to 1.7); 0.8% (0.4 to 1.3) | 1.3% (0.8 to 1.9); 0.8% (0.4 to 1.3) | yes, both |
| 2 | Is the chance of a decision predictable? | 5.1 points (3.6 to 6.9) | 5.0 points (3.4 to 6.7) | yes, both |
| 3 | Is the prediction better than a simple guess? | 5.1 against 31.1 points | 5.0 against 31.5 points | yes, both |
| 4 | Is ±0.5 °C beyond these references? | not reached at 100% of the locations | not reached at 100% of the locations | yes, both |
| 5 | Does the method beat simple acceptance? | 1.2% against 50.6%; 0.8% against 49.3% | 1.3% against 50.4%; 0.8% against 49.4% | yes, both |
| 6 | Does the method beat fixed-threshold MDSVA? | 81% against 26%; 88% against 43% | 82% against 26%; 89% against 43% | yes, both |
| 7 | Is the method useful? | 32.2% (24.2 to 40.4); 50.8% (43.5 to 57.7) | 28.3% (20.7 to 36.1); 47.3% (40.2 to 54.1) | no, both |

Locations without a result: 3 in the official result, 5 without the copies. Fallbrook and Yosemite Village are the two new ones, because they keep fewer than 3 trusted neighbours.

## How to repeat it

```
python correction_first_test.py DATA.zip [DATA.zip ...] --out results-without-copies
```

## Why it cannot happen again

- The download for the second test leaves out every station that carries the number of a USCRN station.
- `second_test.py` also compares the hourly values of the two past years. A neighbour that shows the temperature of the tested station (within 0.06 °C) in more than half of the common hours is left out.
