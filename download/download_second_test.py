"""Download the NOAA data of the second test, 2021 to 2026.

What it does
  1. Gets a few extra weather columns (sun, ground temperature, humidity) for
     60 stations of the first test, 2024 to 2026.
  2. Gets 2021 to 2023 for the 67 locations of the first test, with the same
     nearby stations where they are complete.
  3. Tries the 38 US locations that the first test did not use. A location
     counts when its USCRN station and at least 4 nearby stations have a
     temperature for 80% of the hours in every year from 2021 to 2023.
     For these new locations it then gets 2024 to 2026 as well.
  4. Packs the files:
       KEEP_CLOSED_2021_2023_part1.zip ...      data of the second test
       KEEP_CLOSED_new_2024_2026_part1.zip ...  data of the second test
       weather_2024_2026.zip                    weather columns
       list_of_stations.zip                     lists and checksums only

It compares no stations with each other and shows no temperatures. The data
files stayed closed until the rules of the second test were public.
NOAA lists the USCRN stations a second time under a national number
(USW + WBAN). Such a copy is never used as a nearby station.

  python download_second_test.py

Needs Python 3.8 or later, no extra packages. It can be stopped and started
again: finished files are not downloaded twice.
"""
import csv
import datetime as dt
import gzip
import hashlib
import io
import math
import os
import re
import sys
import time
import urllib.error
import urllib.request
import zipfile
import zlib
from concurrent.futures import ThreadPoolExecutor

# ---- Settings you can change ------------------------------------------------
NEW_LOCATIONS = True  # False = only the 67 old locations (shorter)
AT_ONCE = 4           # downloads at the same time (use 1 or 2 if NOAA refuses)
OUT = "noaa_2021_2023"                # folder that will be created
ZIP_MB = 20                           # start a new zip file at this size
LIST = "list_of_stations.zip"          # stations, log and checksums, no temperatures
WEATHER = "weather_2024_2026.zip"      # sun and ground temperature, 2024 to 2026
# ---- Study rules -------------------------------------------------------------
YEARS = [2021, 2022, 2023]            # unseen everywhere; used to choose
LATER = [2024, 2025, 2026]            # weather columns of the old locations
                                      # (open data), and all files of the new
                                      # locations (unseen)
LAST_HOUR = dt.datetime(2026, 12, 21, 18)
MAX_KM = 150          # how far away a nearby station may be
NEIGHBOURS = 5        # nearby stations to keep for each location
MIN_NEIGHBOURS = 4    # a new location with fewer is skipped
MAX_TRIES = 15        # nearest stations tried before giving up
MIN_COVER = 80        # percent of hours needed in every year
# -----------------------------------------------------------------------------

NCEI = os.environ.get("NCEI_BASE", "https://www.ncei.noaa.gov")
CRN = NCEI + "/pub/data/uscrn/products"
GHCNH = NCEI + "/oa/global-historical-climatology-network/hourly"
BAD_CODES = {"2", "3", "4", "6", "7", "A"}

# USCRN stations used in Oklahoma, and the nearby stations used there
OKLAHOMA = {"OK_Goodwell_2_E", "OK_Goodwell_2_SE", "OK_Stillwater_2_W",
            "OK_Stillwater_5_WNW"}
OKLAHOMA_NEAR = set("""
USW00003965 USW00053993 USW00053913 USW00053936 USW00013969 USW00053986
USW00000212 USW00013909 USI0000KHSD USW00003954 USW00003030 USW00093076
USI0000KE42 USI0000KHQG USW00023020 USW00003045 USW00003070 USW00000213
USW00003024
""".split())
# 12 airports that belong to another study and are left out here (latitude, longitude)
OTHER_STUDY = [(42.361, -71.010), (42.271, -71.873), (41.723, -71.432),
          (41.937, -72.682), (40.639, -73.764), (40.779, -73.880),
          (40.683, -74.169), (40.794, -73.102), (41.164, -73.127),
          (42.747, -73.799), (41.333, -75.723), (41.062, -73.705)]
# The 67 locations of the first test: # location, T = USCRN station,
# N = nearby station (positions from NOAA's lists)
OLD = """
# WA_Darrington_21_NNE
T WA_Darrington_21_NNE 48.54 -121.44 124.1
N USW00004205 48.1606 -122.1589 WA ARLINGTON MUNI AP US
N CAN01102221 49.079 -121.979 CULTUS LAKE CA
N USW00094282 48.4667 -122.4167 WA BURLINGTON SKAGIT AP US
N CAN01100119 49.243 -121.76 AGASSIZ RCS 71113 CA
N USW00024217 48.7992 -122.5406 WA BELLINGHAM INTL AP US
# TX_Edinburg_17_NNE
T TX_Edinburg_17_NNE 26.52 -98.06 19.5
N USW00012983 26.4419 -98.1294 TX EDINBURG INTL AP US
N USW00012959 26.1792 -98.2444 TX MCALLEN MILLER INTL AP US
N USW00012904 26.2303 -97.6556 TX HARLINGEN RIO GRANDE VLY INTL US
N USW00012982 27.2067 -98.1211 TX FALFURRIAS BROOKS AP US
# MI_Gaylord_9_SSW
T MI_Gaylord_9_SSW 44.9 -84.72 445.3
N USW00004878 44.6803 -84.7286 MI GRAYLING AAF AP US
N USW00004863 44.9864 -85.203 MI BELLAIRE ANTRIM CO AP US
N USW00094814 44.3592 -84.6739 MI HOUGHTON LAKE ROSCOMMON CO AP 72638 US
N USW00004884 45.4256 -84.9133 MI HARBOR SPRINGS AP US
N USW00004870 45.3047 -85.2747 MI CHARLEVOIX MUNI AP US
# UT_Brigham_City_28_WNW
T UT_Brigham_City_28_WNW 41.61 -112.54 1509.1
N USW00024180 41.5522 -112.0622 UT BRIGHAM CITY AP US
N USW00094128 41.7864 -111.8519 UT LOGAN CACHE AP US
N USW00024126 41.1942 -112.0169 UT OGDEN HINKLEY AP 72575 US
N USW00024101 41.1167 -111.9667 UT OGDEN HILL AFB US
# MN_Goodridge_12_NNW
T MN_Goodridge_12_NNW 48.3 -95.87 350.5
N USW00094956 48.0667 -96.1833 MN THIEF RIVER FALLS MUNI AP US
N USW00004970 48.8558 -95.6969 MN ROSEAU MUNI AP US
N USW00004912 47.8417 -96.6214 MN CROOKSTON MUNI AP US
N USW00004971 48.9414 -95.3483 MN WARROAD INTL AP US
N CAN05022759 49.02 -95.6 SPRAGUE 71449 CA
# NM_Las_Cruces_20_N
T NM_Las_Cruces_20_N 32.61 -106.74 1318.9
N USW00093041 32.2833 -106.9167 NM LAS CRUCES MUNI AP US
N USI0000K0A0 32.9895 -106.9695 NM SPACEPORT AMERICA US
N USW00023002 32.85 -106.1 NM HOLLOMAN AFB US
N USW00003053 31.8833 -106.7172 NM DONA ANA CO AP AT SAN TERESA US
# IL_Champaign_9_SW
T IL_Champaign_9_SW 40.05 -88.37 213.4
N USW00094870 40.0325 -88.2756 IL CHAMPAIGN URBANA WILLARD AP US
N USW00004896 40.2933 -88.1422 IL RANTOUL ELLIOT FLD AP US
N USW00003887 39.8308 -88.8719 IL DECATUR AP US
N USW00053802 39.4744 -88.2722 IL MATTOON CHARLESTON COLES CO AP US
# NE_Harrison_20_SSE
T NE_Harrison_20_SSE 42.42 -103.73 1342.9
N USW00094053 42.0614 -104.1583 WY TORRINGTON MUNI AP US
N USW00024028 41.8747 -103.6011 NE SCOTTSBLUFF W B HEILIG FLD AP 72566 US
N USW00024017 42.8372 -103.0981 NE CHADRON MUNI AP US
N USI0000KGUR 42.2596 -104.7283 WY CAMP GUERNSEY US
N USW00024044 42.0572 -102.8017 NE ALLIANCE MUNI AP ASOS US
# OR_Riley_10_WSW
T OR_Riley_10_WSW 43.47 -119.69 1396.9
N USW00094185 43.5947 -118.9578 OR BURNS MUNI AP 72683 US
N USW00000387 44.4 -118.9669 OR GRANT COUNTY RGNL AP US
N USI0000KS39 44.287 -120.9038 OR PRINEVILLE US
N USW00000224 44.095 -121.2 OR BEND MUNI AP US
N USW00024230 44.2558 -121.1408 OR REDMOND AP 72692 US
# CO_Cortez_8_SE
T CO_Cortez_8_SE 37.25 -108.5 2448.8
N USW00093069 37.3069 -108.6264 CO CORTEZ MONTEZUMA CO AP US
N USW00023090 36.7436 -108.2294 NM FARMINGTON FOUR CORNERS RGNL A US
N USW00093005 37.1431 -107.7603 CO DURANGO LA PLATA CO AP US
N USW00003011 37.95 -107.9 CO TELLURIDE RGNL AP US
N USW00000165 37.2831 -107.05 CO STEVENS FLD AP US
# CA_Santa_Barbara_11_W
T CA_Santa_Barbara_11_W 34.41 -119.87 5.5
N USW00023190 34.4242 -119.8425 CA SANTA BARBARA MUNI AP 72392 US
N USW00093244 34.6069 -120.0756 CA SANTA YNEZ AP US
N USW00023243 34.6667 -120.4667 CA LOMPOC AP US
N USW00093110 34.2 -119.2042 CA OXNARD VENTURA CO AP US
# TX_Bronte_11_NNE
T TX_Bronte_11_NNE 32.04 -100.24 608.7
N USW00023033 32.4733 -100.4664 TX SWEETWATER AVENGER FLD US
N USW00013910 32.4333 -99.85 TX ABILENE DYESS AFB US
N USW00013962 32.4106 -99.6819 TX ABILENE RGNL AP 72266 US
N USW00023034 31.3714 -100.4925 TX SAN ANGELO 72263 US
N USW00000276 31.8411 -99.4039 TX COLEMAN MUNI AP US
# OH_Wooster_3_SSE
T OH_Wooster_3_SSE 40.76 -81.91 335.9
N USW00004842 40.8733 -81.8886 OH WOOSTER WAYNE CO AP US
N USW00014895 40.9181 -81.4433 OH AKRON CANTON AP 72521 US
N USW00014813 41.0372 -81.4633 OH AKRON FULTON INTL AP US
N USW00014891 40.8203 -82.5178 OH MANSFIELD LAHM RGNL AP 72420 US
# ME_Limestone_4_NNW
T ME_Limestone_4_NNW 46.96 -67.88 224.6
N USW00014607 46.8706 -68.0172 ME CARIBOU WFO 72712 US
N USW00014604 46.6833 -68.05 ME PRESQUE ISLE MUNI AP 72713 US
N USW00004836 47.2853 -68.3072 ME FRENCHVILLE NTHRN AROOSTOOK AP US
N CAN08101303 47.417 -68.324 EDMUNDSTON 71590 CA
N CAN08105603 46.152 -67.543 WOODSTOCK NEWBRIDGE 71606 CA
# AR_Batesville_8_WNW
T AR_Batesville_8_WNW 35.82 -91.78 138.7
N USW00053934 35.7261 -91.6472 AR BATESVILLE RGNL AP US
N USW00013917 35.6333 -91.1667 AR NEWPORT MUNI AP US
N USW00000133 35.6 -92.45 AR CLINTON MUNI AP US
N USW00053985 35.2119 -91.7369 AR SEARCY MUNI AP US
N USW00093991 36.1253 -90.9244 AR WALNUT RIDGE MUNI AP US
# WI_Necedah_5_WNW
T WI_Necedah_5_WNW 44.06 -90.17 284.4
N USW00094930 43.9333 -90.2667 WI VOLK FLD ANG US
N USI0000K82C 43.8387 -90.1377 WI MAUSTON NEW LISBON UNION US
N USW00004826 44.3592 -89.8369 WI WISCONSIN RAPIDS ALEXANDER FLD US
N USW00094940 43.9667 -90.7333 WI SPARTA FT MCCOY US
N USW00000286 44.2511 -90.855 WI BLACK RIVER FALLS AREA AP US
# NV_Mercury_3_SSW
T NV_Mercury_3_SSW 36.62 -116.02 1001.0
N USW00023141 36.5833 -115.6833 NV INDIAN SPRINGS 74614 US
N USW00053123 36.2119 -115.1939 NV LAS VEGAS AIR TERMINAL US
N USW00023112 36.25 -115.0333 NV LAS VEGAS NELLIS AFB US
N USW00023169 36.0719 -115.1633 NV MCCARRAN INTL AP 72386 US
N USW00053127 35.9761 -115.1325 NV LAS VEGAS HENDERSON AP US
# TX_Palestine_6_WNW
T TX_Palestine_6_WNW 31.77 -95.72 116.7
N USW00093983 31.7797 -95.7064 TX PALESTINE MUNI AP 74750 US
N USW00053912 32.0317 -96.3994 TX CORSICANA CAMPBELL FLD US
N USW00013972 32.3586 -95.4039 TX TYLER POUNDS FLD US
# NY_Ithaca_13_E
T NY_Ithaca_13_E 42.44 -76.24 374.3
N USI0000KN03 42.5926 -76.2149 NY CORTLAND CO CHASE FLD US
N USW00094761 42.4833 -76.4667 NY ITHACA TOMPKINS CO US
N USW00004725 42.1997 -75.9847 NY BINGHAMTON 72515 US
N USI0000K6B9 42.914 -76.4408 NY SKANEATELES AERO DROME US
N USW00014748 42.1567 -76.9028 NY ELMIRA CORNING RGNL AP US
# MT_Dillon_18_WSW
T MT_Dillon_18_WSW 45.15 -113.0 1820.0
N USW00024138 45.2583 -112.5545 MT DILLON AP 72770 US
N USI0000KRVF 45.5354 -112.3023 MT RUBY VALLEY FIELD US
N USW00024196 45.1167 -113.8833 ID SALMON LEMHI CO AP US
N USW00024135 45.9644 -112.5014 MT BUTTE BERT MOONEY AP 72774 US
# SC_McClellanville_7_NE
T SC_McClellanville_7_NE 33.15 -79.36 2.7
N USW00000391 33.3169 -79.3169 SC GEORGETOWN COUNTY AP US
N USW00000390 32.9 -79.7831 SC MT PLEASANT RGNL AP FASION FLD US
N USW00000191 33.1831 -80.0331 SC BERKELEY CO AP US
N USW00013880 32.8994 -80.0408 SC CHARLESTON INTL AP 72208 US
# SD_Aberdeen_35_WNW
T SD_Aberdeen_35_WNW 45.71 -99.12 596.5
N USW00014929 45.4558 -98.4133 SD ABERDEEN 72659 US
N USW00000321 46.1669 -98.0831 ND OAKES MUNI AP US
N USW00094052 45.5494 -100.4086 SD MOBRIDGE MUNI AP US
N USW00000318 46.2181 -100.245 ND LINTON MUNI AP US
N USW00000150 46.2169 -97.6331 ND GWINNER ROGER MELROE FLD AP US
# AZ_Elgin_5_S
T AZ_Elgin_5_S 31.59 -110.5 1466.4
N USW00053146 31.6056 -110.4281 AZ FT HUACHUCA PIONEER AIRFIELD US
N USW00003124 31.5883 -110.3442 AZ FORT HUACHUCA 72273 US
N USW00003196 31.4208 -110.8467 AZ NOGALES INTL AP US
N USW00023109 32.1667 -110.8833 AZ DAVIS MONTHAN AFB US
N USW00023160 32.1317 -110.9564 AZ TUCSON INTL AP 72274 US
# KY_Bowling_Green_21_NNE
T KY_Bowling_Green_21_NNE 37.25 -86.23 240.8
N USW00000361 37.0331 -85.95 KY GLASGOW MUNI AP US
N USW00093808 36.9647 -86.4239 KY BOWLING GREEN WARREN CO AP US
N USI0000KEKX 37.686 -85.925 KY ADDINGTON FLD US
N USW00013807 37.9 -85.9667 KY FT KNOX GODMAN AAF 72424 US
N USI0000KM21 37.2262 -87.1564 KY MUHLENBERG CO/GREENVILLE AIRFI US
# AZ_Williams_35_NNW
T AZ_Williams_35_NNW 35.75 -112.33 1825.8
N USW00003195 35.9458 -112.1553 AZ GRAND CANYON NP AP US
N USW00000221 35.3 -112.2 AZ H A CLARK MEMORIAL FLD AP US
N USW00003103 35.1442 -111.6664 AZ FLAGSTAFF AP 72375 US
N USW00000375 34.85 -111.7831 AZ SEDONA AP US
N USW00023184 34.6492 -112.4222 AZ PRESCOTT LOVE FLD US
# WY_Lander_11_SSE
T WY_Lander_11_SSE 42.67 -108.66 1759.6
N USW00024021 42.8153 -108.7261 WY LANDER AP 72576 US
N USW00024061 43.0661 -108.4772 WY RIVERTON US
N USW00094086 42.7956 -109.8069 WY PINEDALE WENZ FLD AP US
N USI0000KHSG 43.7167 -108.3833 WY HOT SPRINGS CO ARPT/THERMOPOLI US
N USW00024164 42.5781 -110.1097 WY BIG PINEY MARBLETON AP 72671 US
# MN_Sandstone_6_W
T MN_Sandstone_6_W 46.11 -92.99 344.4
N USW00000237 46.0231 -92.895 MN FIELD OF DREAMS AP US
N USW00004940 45.8858 -93.2717 MN MORA MUNI AP US
N USW00004954 46.4186 -92.8045 MN MOOSE LAKE CARLTON AP US
N USW00004969 45.6978 -92.9528 MN RUSH CITY RGNL AP US
N USW00004972 45.8225 -92.3725 WI SIREN BURNETT CO AP US
# WA_Spokane_17_SSW
T WA_Spokane_17_SSW 47.41 -117.52 691.0
N USW00024157 47.6217 -117.5281 WA SPOKANE INTL AP 72785 US
N USW00024114 47.6333 -117.65 WA FAIRCHILD AFB US
N USW00094176 47.6858 -117.3214 WA SPOKANE FELTS FLD US
N USW00094119 47.9742 -117.4292 WA DEER PARK AP 72787 US
N USW00024136 47.7667 -116.8167 ID COEUR D ALENE AIR TERMINAL US
# NC_Durham_11_W
T NC_Durham_11_W 35.97 -79.09 171.3
N USW00013722 35.8922 -78.7819 NC RALEIGH AP 72306 US
N USW00093783 36.0475 -79.4739 NC BURLINGTON ALAMANCE RGNL AP US
N USW00003722 36.2847 -78.9842 NC ROXBORO PERSON CO AP US
N USW00003723 35.5822 -79.1011 NC SANFORD RGNL AP US
N USW00003711 36.3614 -78.5289 NC HENDERSON OXFORD AP US
# LA_Monroe_26_N
T LA_Monroe_26_N 32.88 -92.11 26.8
N USW00053992 32.7561 -91.8806 LA BASTROP MOREHOUSE MEM AP US
N USW00013942 32.5156 -92.03 LA MONROE RGNL AP US
N USW00093992 33.2208 -92.8142 AR EL DORADO GOODWIN FLD US
N USW00053919 33.6361 -91.7556 AR MONTICELLO MUNI AP US
N USW00000373 33.6169 -92.7669 AR HARRELL FIELD AP US
# MO_Chillicothe_22_ENE
T MO_Chillicothe_22_ENE 39.86 -93.14 253.9
N USW00053916 39.8197 -93.5769 MO CHILLICOTHE AGRI-SCIENCE CTR US
N USW00014938 40.0967 -92.5469 MO KIRKSVILLE RGNL AP US
N USW00013991 39.1167 -93.1833 MO MARSHALL CAA AP US
N USW00054939 40.6839 -92.9011 IA CENTERVILLE MUNI AP US
# TX_Muleshoe_19_S
T TX_Muleshoe_19_S 33.95 -102.77 1140.6
N USW00023077 34.4333 -103.0833 NM CLOVIS MUNICIPAL AP US
N USW00023008 34.3833 -103.3167 NM CLOVIS CANNON AFB US
N USW00023042 33.6542 -101.8142 TX LUBBOCK 72267 US
N USW00023097 34.1667 -101.7167 TX PLAINVIEW HALE COUNTY AP US
# FL_Titusville_7_E
T FL_Titusville_7_E 28.61 -80.69 0.9
N USW00012868 28.4833 -80.5667 FL CAPE KENNEDY AFS 74794 US
N USW00012867 28.2333 -80.6 FL COCOA BEACH PATRICK AFB 74795 US
N USW00012838 28.0997 -80.6356 FL MELBOURNE INTL AP 72204 US
N USW00012854 28.7794 -81.2436 FL ORLANDO SANFORD AP US
N USW00012841 28.5467 -81.3356 FL ORLANDO EXECUTIVE AP US
# CO_Boulder_14_W
T CO_Boulder_14_W 40.03 -105.54 2995.6
N USW00000160 40.0331 -105.2169 CO BOULDER MUNI AP US
N USI0000KGNB 40.0897 -105.9172 CO GRANBY GRAND CO US
N USW00000164 40.1669 -105.1669 CO VANCE BRAND AP US
N USW00003065 39.9 -105.1167 CO BROOMFIELD JEFFERSON CO AP US
N USW00000161 40.0169 -105.05 CO ERIE MUNI AP US
# SD_Sioux_Falls_14_NNE
T SD_Sioux_Falls_14_NNE 43.73 -96.62 485.9
N USW00014944 43.5878 -96.7294 SD SIOUX FALLS 72651 US
N USW00054926 43.6211 -96.2158 MN LUVERNE QUENTIN AP US
N USW00094902 44.3 -96.8 SD BROOKINGS US
N USW00094927 43.645 -95.5803 MN WORTHINGTON 2 NNE US
# CA_Yosemite_Village_12_W
T CA_Yosemite_Village_12_W 37.75 -119.82 2017.8
N USW00023257 37.2858 -120.5178 CA MERCED MUNI AP US
N USI0000KCPU 38.1461 -120.6482 CA CALAVERAS CO MAURY RASMUSSEN F US
N USW00003181 37.6333 -118.85 CA MAMMOTH YOSEMITE AP US
# PA_Avondale_2_N
T PA_Avondale_2_N 39.85 -75.78 121.9
N USW00000136 39.9831 -75.8669 PA CHESTER CO GO CARLSON AP US
N USI0000KOQN 39.9901 -75.5819 PA BRANDYWINE ARPT WEST CHESTER US
N USW00013781 39.6744 -75.6056 DE WILMINGTON NEW CASTLE CO AP 72418 US
N USW00054782 40.2381 -75.5547 PA HERITAGE FLD AP US
# CO_Dinosaur_2_E
T CO_Dinosaur_2_E 40.24 -108.96 1847.7
N USI0000K4V0 40.094 -108.763 CO RANGELY GENERAL AIRPORT US
N USW00094030 40.4431 -109.5128 UT VERNAL MUNI AP US
N USI0000K74V 40.2783 -110.0513 UT ROOSEVELT MUNI US
N USW00094050 40.0444 -107.8883 CO MEEKER AP US
N USI0000KU69 40.1919 -110.381 UT DUCHESNE MUNI US
# CA_Fallbrook_5_NE
T CA_Fallbrook_5_NE 33.43 -117.19 347.5
N USI0000KL18 33.35 -117.25 CA FALLBROOK COMM ARPK US
N USI0000KF70 33.5742 -117.1285 CA FRENCH VALLEY US
N USW00003154 33.3042 -117.355 CA CAMP PENDLETON MCAS US
N USW00053121 33.2194 -117.3497 CA OCEANSIDE MUNI AP US
# CA_Redding_12_WNW
T CA_Redding_12_WNW 40.65 -122.6 432.2
N USW00000117 40.7469 -122.9219 CA LONNIE POOL FLD WEAVERVILLE AP US
N USW00024257 40.5147 -122.2978 CA REDDING AP 72592 US
N USW00000346 40.9831 -122.6939 CA TRINITY CENTER AP US
N USW00024216 40.1519 -122.2547 CA RED BLUFF MUNI AP 72591 US
N USW00024215 41.315 -122.3172 CA MT SHASTA US
# KS_Oakley_19_SSW
T KS_Oakley_19_SSW 38.87 -100.96 874.8
N USI0000KOEL 39.1099 -100.8164 KS OAKLEY MUNI US
N USI0000KTQK 38.4743 -100.8849 KS SCOTT CITY MUNI US
N USW00003037 39.4275 -101.0464 KS COLBY SHALTZ FLD AP US
N USW00023065 39.3669 -101.7003 KS GOODLAND 72465 US
N USW00023064 37.9219 -100.7242 KS GARDEN CITY RGNL AP US
# GA_Brunswick_23_S
T GA_Brunswick_23_S 30.8 -81.45 7.6
N USW00013878 31.1528 -81.3906 GA BRUNSWICK-MCKINNON AP US
N USW00013889 30.4847 -81.7019 FL JACKSONVILLE 72206 US
N USW00053883 31.2589 -81.4661 GA BRUNSWICK GLYNCO AP US
N USW00053860 30.3369 -81.5128 FL JACKSONVILLE CRAIG MUNI AP 74782 US
# TX_Monahans_6_ENE
T TX_Monahans_6_ENE 31.62 -102.8 830.3
N USW00003031 31.925 -102.3875 TX ODESSA SCHLEMEYER FLD US
N USW00023023 31.9433 -102.1892 TX MIDLAND ODESSA 72265 US
N USW00023091 30.9119 -102.9172 TX FT STOCKTON PECOS CO AP US
N USW00003071 32.0364 -102.1011 TX MIDLAND AIRPARK US
N USW00000349 32.3311 -102.53 TX ANDREWS COUNTY AP US
# MS_Holly_Springs_4_N
T MS_Holly_Springs_4_N 34.82 -89.43 147.5
N USW00063808 34.9786 -89.7867 MS OLIVE BRANCH AP US
N USI0000KFYE 35.2077 -89.3945 TN FAYETTE COUNTY US
N USW00053806 34.3833 -89.55 MS OXFORD UNIV US
N USW00013893 35.0564 -89.9864 TN MEMPHIS INTL AP 72334 US
N USI0000KPMU 34.3635 -89.8926 MS PANOLA CO US
# ID_Murphy_10_W
T ID_Murphy_10_W 43.2 -116.75 1204.0
N USW00000264 43.5811 -116.5231 ID NAMPA MUNI AP US
N USW00094195 43.65 -116.6333 ID CALDWELL INDUSTRIAL AP US
N USW00024131 43.5669 -116.2406 ID BOISE AIR TERMINAL 72681 US
N USW00024106 43.05 -115.8667 ID MTN HOME AFB US
N USW00024162 44.0142 -117.0081 OR ONTARIO US
# AL_Gadsden_19_N
T AL_Gadsden_19_N 34.28 -85.96 351.1
N USW00000440 34.2686 -85.8581 AL CULLMAN RGNL AP FOLSOM FLD US
N USW00000284 34.6889 -86.0061 AL SCOTTSBORO MUNI AP WORD FLD US
N USW00063896 34.6942 -85.9997 AL SCOTTSBORO 2 NE US
N USW00093801 34.3483 -85.1617 GA ROME R B RUSSELL AP 72320 US
N USW00013871 33.5906 -85.8478 AL ANNISTON METRO AP US
# ME_Old_Town_2_W
T ME_Old_Town_2_W 44.92 -68.7 38.7
N USW00014606 44.7978 -68.8186 ME BANGOR INTL AP 72607 US
N USW00014616 44.45 -68.3667 ME BAR HARBOR AP US
N USW00014610 45.6478 -68.6925 ME MILLINOCKET MUNI AP US
N USW00014615 44.5333 -69.6667 ME WATERVILLE LEFLEUR AP US
N USW00094626 45.4619 -69.5956 ME GREENVILLE MAINE FORESTRY SVC 72619 US
# MI_Chatham_1_SE
T MI_Chatham_1_SE 46.33 -86.92 266.7
N USW00054813 46.4119 -86.6506 MI MUNSING LAKESHORE US
N USW00094836 46.35 -87.4 MI GWINN K I SAWYER AFB US
N USW00094853 45.7333 -87.0833 MI ESCANABA DELTA CO AP US
N USW00004881 45.9833 -86.1833 MI MANISTIQUE SCHOOLCRAFT CO AP US
# ND_Northgate_5_ESE
T ND_Northgate_5_ESE 48.96 -102.17 561.4
N CAN04012403 49.21 -102.97 ESTEVAN A 71862 CA
N CAN04012410 49.22 -102.97 ESTEVAN 71559 CA
N USW00000300 48.3011 -102.4061 ND STANLEY MUNI AP US
N USW00000287 48.9289 -103.2969 ND CROSBY MUNI AP US
N USW00000289 48.3811 -102.8981 ND TIOGA MUNI AP US
# SD_Pierre_24_S
T SD_Pierre_24_S 44.01 -100.35 647.4
N USW00024025 44.3819 -100.2864 SD PIERRE RGNL AP 72656 US
N USW00094990 43.3892 -99.8433 SD WINNER WILEY FLD US
N USW00094943 43.7667 -99.3183 SD CHAMBERLAIN MUNI AP 72653 US
N USW00024024 44.0511 -101.6014 SD PHILIP AP US
# WA_Quinault_4_NE
T WA_Quinault_4_NE 47.51 -123.81 87.2
N USW00094227 47.2383 -123.1414 WA SHELTON AP US
N USW00094225 46.9728 -123.9308 WA HOQUIAM BOWERMAN AP US
N USW00094266 48.1219 -123.5067 WA PORT ANGELES FAIRCHILD INTL AP US
N USW00094240 47.9369 -124.5575 WA QUILLAYUTE AP 72797 US
# IL_Shabbona_5_NNE
T IL_Shabbona_5_NNE 41.84 -88.85 262.4
N USW00004871 41.9317 -88.7081 IL DE KALB TAYLOR MUNI AP US
N USW00004890 41.8928 -89.0781 IL ROCHELLE MUNI AP US
N USW00004808 41.7714 -88.4814 IL CHICAGO AURORA MUNI AP US
N USW00094822 42.1933 -89.0933 IL ROCKFORD GTR ROCKFORD AP 72543 US
N USW00094892 41.8964 -88.2511 IL CHICAGO W CHICAGO DUPAGE AP US
# MO_Salem_10_W
T MO_Salem_10_W 37.63 -91.72 365.2
N USW00003938 37.75 -92.15 MO WAYNESVILLE REGNL AP US
N USW00013997 38.1317 -91.7647 MO VICHY ROLLA NATL AP 72442 US
N USI0000KLBO 37.6483 -92.6524 MO FLOYD W JONES LEBANON US
N USW00053901 36.8792 -91.9053 MO W PLAINS MUNI AP US
# WY_Moose_1_NNE
T WY_Moose_1_NNE 43.66 -110.71 1970.8
N USW00024166 43.6 -110.7333 WY JACKSON HOLE AP US
N USW00004135 43.7425 -111.0975 ID DRIGGS-REED MEM AP US
N USI0000K46U 43.1846 -111.0424 WY ALPINE US
N USW00094194 43.8322 -111.8075 ID REXBURG MADISON CO AP US
N USI0000KAFO 42.7112 -110.9422 WY AFTON MUNI US
# GA_Watkinsville_5_SSE
T GA_Watkinsville_5_SSE 33.78 -83.38 225.9
N USW00013873 33.9478 -83.3272 GA ATHENS BEN EPPS AP 72311 US
N USW00003832 33.9828 -83.6681 GA WINDER BARROW CO AP US
N USW00000394 34.1469 -83.5611 GA JACKSON COUNTY AP US
N USI0000KCVC 33.6333 -83.85 GA ATLANTA (COVINGTON MUNI US
N USW00063834 34.095 -82.8158 GA ELBERT CO AP US
# ID_Arco_17_SW
T ID_Arco_17_SW 43.46 -113.55 1804.4
N USW00094161 43.5 -114.3 ID HAILEY FRIEDMAN MEM AP US
N USW00024156 42.9197 -112.5722 ID POCATELLO RGNL AP 72578 US
N USW00024133 42.5453 -113.7686 ID BURLEY MUNI AP US
N USW00004110 42.7272 -114.4547 ID JEROME CO AP US
N USW00024142 42.9167 -114.7667 ID GOODING MUNI AP US
# NE_Whitman_5_ENE
T NE_Whitman_5_ENE 42.06 -101.44 1140.0
N USW00094087 41.9644 -100.5686 NE THEDFORD THOMAS CO AP US
N USW00094063 41.1192 -101.7681 NE OGALLALA SEARLE FLD AP US
N USW00024032 42.8586 -100.5514 NE VALENTINE MILLER FLD AP 72567 US
N USW00024023 41.1219 -100.6689 NE N PLATTE RGNL AP 72562 US
N USW00094975 42.5769 -100.0006 NE AINSWORTH MUNI AP US
# IA_Des_Moines_17_E
T IA_Des_Moines_17_E 41.55 -93.28 280.7
N USW00004977 41.6742 -93.0217 IA NEWTON MUNI AP US
N USW00004938 41.6911 -93.5661 IA ANKENY RGNL AP US
N USW00014933 41.5339 -93.6531 IA DES MOINES INTL AP 72546 US
N USW00004962 41.2986 -93.1136 IA KNOXVILLE MUNI AP US
N USW00004964 41.4 -92.9458 IA PELLA MUNI AP US
# NY_Millbrook_3_W
T NY_Millbrook_3_W 41.78 -73.74 125.9
N USW00014757 41.6258 -73.8817 NY POUGHKEEPSIE AP US
N USW00014714 41.5 -74.1 NY STEWART FLD US
N USW00054734 41.3722 -73.4833 CT DANBURY MUNI AP US
N USW00004789 41.5092 -74.2644 NY MONTGOMERY ORANGE CO AP US
N USW00064707 41.4833 -73.1333 CT OXFORD WATERBURY US
# SC_Blackville_3_W
T SC_Blackville_3_W 33.35 -81.32 96.6
N USW00000194 33.25 -81.3831 SC BARNWELL RGNL AP US
N USI0000KAQX 32.9951 -81.2702 SC ALLENDALE COUNTY AIRPORT US
N USW00053854 33.4639 -80.8533 SC ORANGEBURG MUNI AP US
N USW00000193 33.65 -81.6831 SC AIKEN MUNICIPAL AIRPORT US
N USW00003820 33.3653 -81.9636 GA AUGUSTA BUSH FLD AP 72218 US
# Selma
T AL_Selma_13_WNW 32.46 -87.24 58.8
T AL_Selma_6_SSE 32.33 -86.98 47.9
N USI0000KSEM 32.3439 -86.9878 AL CRAIG FLD US
N USI0000K1A9 32.4387 -86.5127 AL PRATTVILLE GROUBY FLD US
N USW00063893 32.7169 -87.6225 AL GREENSBORO 2 WNW US
N USW00013895 32.2997 -86.4075 AL MONTGOMERY AP 72226 US
N USW00013821 32.3833 -86.35 AL MAXWELL AFB US
N USW00063874 31.8467 -86.6142 AL GREENVILLE MAC CRENSHAW MEM AP US
# Newton
T GA_Newton_11_SW 31.19 -84.45 47.5
T GA_Newton_8_W 31.31 -84.47 53.6
N USI0000KCXU 31.2129 -84.2368 GA CAMILLA MITCHELL CO US
N USW00053882 30.9833 -84.6333 GA BAINBRIDGE DECATUR AP US
N USW00013869 31.5364 -84.1958 GA ALBANY SW GEORGIA RGNL AP 72216 US
N USW00063835 31.3969 -84.8953 GA EARLY CO AP US
N USW00000267 30.9019 -83.8811 GA THOMASVILLE RGNL AP US
N USW00053817 31.0833 -83.8 GA MOULTRIE AP US
# Wolf_Point
T MT_Wolf_Point_29_ENE 48.31 -105.1 635.5
T MT_Wolf_Point_34_NE 48.49 -105.21 805.6
N USW00094017 48.0942 -105.5783 MT WOLF PT INTL AP US
N USI0000KPWD 48.7903 -104.5338 MT SHER WOOD US
N CAN040318MN 49.05 -105.48 CORONACH SPC 71516 CA
N CAN04036844 49.168 -105.979 ROCKGLEN (AUT) 71135 CA
N USW00094028 47.7167 -104.1833 MT SIDNEY RICHLAND MUNI AP US
N USW00094099 48.2542 -103.7467 ND WILLISTON AP US
# Asheville
T NC_Asheville_13_S 35.42 -82.56 641.0
T NC_Asheville_8_SSW 35.49 -82.61 655.6
N USW00003812 35.4317 -82.5378 NC ASHEVILLE AP 72315 US
N USW00053890 35.4281 -81.935 NC RUTHERFORD CO AP US
N USI0000K24A 35.3174 -83.2099 NC JACKSON CO US
N USW00013886 34.8486 -82.35 SC GREENVILLE DWTN AP US
N USW00003870 34.8833 -82.2197 SC GREER 72312 US
N USW00000271 34.8169 -82.7 SC PICKENS CO AP US
# Lincoln
T NE_Lincoln_11_SW 40.7 -96.85 418.2
T NE_Lincoln_8_ENE 40.85 -96.57 362.4
N USW00014939 40.8478 -96.7647 NE LINCOLN AP 72551 US
N USW00000323 41.2331 -96.6 NE WAHOO MUNI AP US
N USW00094947 40.3014 -96.7539 NE BEATRICE MUNI AP US
N USW00004992 41.1961 -96.1119 NE MILLARD AP OMAHA US
N USW00000470 40.9483 -95.9172 NE PLATTSMOUTH MUNI AP US
N USW00014949 41.1167 -95.9167 NE BELLEVUE OFFUTT AFB 72554 US
# Durham
T NH_Durham_2_N 43.17 -70.93 36.3
T NH_Durham_2_SSW 43.11 -70.95 19.2
N USW00004743 43.0833 -70.8167 NH PORTSMOUTH PEASE AFB US
N USW00054791 43.2794 -70.9242 NH ROCHESTER SKYHAVEN AP US
N USW00064709 43.3936 -70.7078 ME SANFORD RGNL AP US
N USW00014710 42.9297 -71.4356 NH MANCHESTER AP US
N USW00014745 43.205 -71.5025 NH CONCORD ASOS 72605 US
N USW00094723 42.7125 -71.1256 MA LAWRENCE MUNI AP US
# Kingston
T RI_Kingston_1_NW 41.49 -71.54 35.1
T RI_Kingston_1_W 41.48 -71.54 32.3
N USW00054752 41.5972 -71.4122 RI N KINGSTOWN QUONSET STATE AP US
N USW00014787 41.53 -71.2833 RI NEWPORT STATE AP US
N USW00014794 41.3508 -71.8056 RI WESTERLY STATE AP US
N USW00014765 41.7225 -71.4325 RI PROVIDENCE 72507 US
N USW00094793 41.1681 -71.5778 RI BLOCK ISLAND STATE AP US
N USW00014707 41.3281 -72.0489 CT GROTON NEW LONDON AP US
"""


def old_locations():
    """[(area, [(name, lat, lon, elev)], [(id, lat, lon, name)])]"""
    out = []
    for line in OLD.strip().splitlines():
        kind, rest = line.split(" ", 1)
        if kind == "#":
            out.append((rest, [], []))
        elif kind == "T":
            name, lat, lon, elev = rest.split(" ")
            out[-1][1].append((name, float(lat), float(lon), elev))
        else:
            sid, lat, lon, name = rest.split(" ", 3)
            out[-1][2].append((sid, float(lat), float(lon), name))
    return out


def fetch(url, path, tries=5):
    """Download url to path. True = ready, False = NOAA has no such file."""
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return True
    part = path + ".part"
    for attempt in range(1, tries + 1):
        try:
            ask = urllib.request.Request(url, headers={"Accept-Encoding": "gzip"})
            with urllib.request.urlopen(ask, timeout=90) as r:
                want = r.headers.get("Content-Length")
                packed = r.headers.get("Content-Encoding", "").lower() == "gzip"
                unpack = zlib.decompressobj(31) if packed else None
                got = 0
                with open(part, "wb") as f:
                    while True:
                        block = r.read(1 << 16)
                        if not block:
                            break
                        got += len(block)
                        f.write(unpack.decompress(block) if packed else block)
                    if packed:
                        f.write(unpack.flush())
            if (want and int(want) != got) or (packed and not unpack.eof):
                raise OSError("download was cut off")
            with open(part, "rb") as f:
                page = f.read(1) == b"<"     # a web page instead of data
            if page:
                os.remove(part)
                return False
            os.replace(part, path)
            return True
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):   # some NOAA folders answer 403 for "no such file"
                return False
            problem = e
        except (OSError, zlib.error) as e:   # includes URLError, timeouts, resets
            problem = e
        if attempt > 1:
            print(f"      try {attempt} of {tries} failed: {problem}")
        if attempt < tries:
            time.sleep(4 * attempt)
    raise SystemExit(f"\nCould not download:\n  {url}\n"
                     "Check the connection and run the script again. "
                     "It continues where it stopped.")


def km(lat1, lon1, lat2, lon2):
    a, b = math.radians(lat1), math.radians(lat2)
    h = (math.sin((b - a) / 2) ** 2 + math.cos(a) * math.cos(b)
         * math.sin(math.radians(lon2 - lon1) / 2) ** 2)
    return 12742 * math.asin(math.sqrt(h))


def hours_in(year):
    end = min(dt.datetime(year, 12, 31, 23), LAST_HOUR)
    return int((end - dt.datetime(year, 1, 1)).total_seconds() // 3600) + 1


def metres(feet):
    """Feet to metres. NOAA writes UN when a height is unknown."""
    try:
        return round(float(feet) * 0.3048, 1)
    except ValueError:
        return ""


def read_crn_list(path):
    """Return every USCRN and regional station as a dictionary."""
    out = []
    with open(path, encoding="utf-8", errors="replace", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            r = {(k or "").strip(): (v or "").strip()
                 for k, v in r.items() if not isinstance(v, list)}
            try:
                lat, lon = float(r["LATITUDE"]), float(r["LONGITUDE"])
            except (KeyError, ValueError):
                continue
            out.append({
                "name": "_".join((r["STATE"], r["LOCATION"], r["VECTOR"])
                                 ).replace(" ", "_"),
                "lat": lat, "lon": lon,
                "own": "USW" + r.get("WBAN", "").zfill(8),
                "elev": metres(r.get("ELEVATION", "")),
                "use": (r["COUNTRY"] == "US" and r["STATE"] not in ("AK", "HI")
                        and r["NETWORK"] == "USCRN"
                        and r["STATUS"] == "Commissioned"
                        and r["OPERATION"] == "Operational")})
    if sum(s["use"] for s in out) < 60:
        raise SystemExit(f"The USCRN list could not be read as expected: {path}")
    return out


def spread_order(left, near):
    """Order the unused stations: each next one is the farthest from all others
    already used or chosen. The result depends on positions only."""
    left = sorted(left, key=lambda s: s["name"])
    gap = [min(km(s["lat"], s["lon"], *p) for p in near) for s in left]
    order = []
    while left:
        i = max(range(len(left)), key=lambda j: gap[j])
        s = left.pop(i)
        gap.pop(i)
        order.append(s)
        gap = [min(g, km(s["lat"], s["lon"], t["lat"], t["lon"]))
               for g, t in zip(gap, left)]
    return order


def read_ghcnh_list(path):
    """Return [(id, lat, lon, name)]; accepts spaced or comma-separated lists."""
    raw = open(path, "rb").read()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    row = re.compile(r"^\s*\"?([A-Z]{2}[A-Z0-9_\-]{9})\"?[\s,]+(-?\d+\.\d+)[\s,]+"
                     r"(-?\d+\.\d+)[\s,]+(-?\d+(?:\.\d+)?)?[\s,]*(.*)$")
    out = []
    for line in raw.decode("utf-8", "replace").splitlines():
        m = row.match(line)
        if m:
            name = re.sub(r"[\s,]+", " ", m.group(5)).strip()
            out.append((m.group(1), float(m.group(2)), float(m.group(3)), name))
    if not out:
        raise SystemExit(f"Could not read the station list: {path}")
    return out


def finished(small):
    """Return (percent of hours, elevation, path) if this file is ready."""
    if os.path.exists(small) and os.path.exists(small + ".info"):
        p = open(small + ".info", encoding="utf-8").read().split()
        return float(p[0]), p[1] if len(p) > 1 else "", small
    return None


def finish(small, percent, height=""):
    with open(small + ".info", "w", encoding="utf-8") as f:
        f.write(f"{percent:.1f} {height}")
    os.replace(small + ".part", small)
    return round(percent, 1), height, small


CRN_COLUMNS = (("UTC_DATE", 1), ("UTC_TIME", 2), ("T_CALC", 8), ("T_HR_AVG", 9),
               ("SOLARAD", 13), ("SOLARAD_FLAG", 14), ("SUR_TEMP_TYPE", 19),
               ("SUR_TEMP", 20), ("SUR_TEMP_FLAG", 21), ("RH_HR_AVG", 26),
               ("RH_HR_AVG_FLAG", 27))


def get_crn(name, year):
    fn = f"CRNH0203-{year}-{name}.txt"
    small = os.path.join(OUT, "uscrn", fn)
    done = finished(small)
    if done:
        return done
    raw = small + ".raw"
    if not fetch(f"{CRN}/hourly02/{year}/{fn}", raw):
        return None
    hours = set()
    with open(raw, encoding="latin-1") as f, \
            open(small + ".part", "w", encoding="utf-8") as out:
        out.write("|".join(c for c, _ in CRN_COLUMNS) + "\n")
        for line in f:
            p = line.split()
            if "\0" in line or len(p) < 28:     # damaged line
                continue
            out.write("|".join(p[i] for _, i in CRN_COLUMNS) + "\n")
            t = dt.datetime.strptime(p[1] + p[2], "%Y%m%d%H%M")
            if t.year == year and t <= LAST_HOUR and float(p[8]) > -9000:
                hours.add(t)
    os.remove(raw)
    return finish(small, 100 * len(hours) / hours_in(year))


def get_ghcnh(sid, year):
    name = f"GHCNh_{sid}_{year}"
    small = os.path.join(OUT, "ghcnh", name + ".txt")
    done = finished(small)
    if done:
        return done
    raw = small + ".raw"
    if not fetch(f"{GHCNH}/access/by-year/{year}/psv/{name}.psv", raw):
        return None
    must = ("DATE", "temperature", "temperature_Quality_Code",
            "temperature_Source_Code", "dew_point_temperature")
    extra = ("wind_speed", "wind_speed_Quality_Code")
    hours, height = set(), ""
    with open(raw, encoding="utf-8", errors="replace", newline="") as f:
        rows = csv.reader((x.replace("\0", "") for x in f), delimiter="|",
                          quoting=csv.QUOTE_NONE)
        head = [h.strip().strip('"') for h in next(rows, [])]
        if any(k not in head for k in must):
            raise SystemExit(f"\nThe file layout has changed: {raw}")
        keep = must + tuple(k for k in extra if k in head)
        cols = [head.index(k) for k in keep]
        elev = head.index("ELEVATION") if "ELEVATION" in head else None
        with open(small + ".part", "w", encoding="utf-8") as out:
            out.write("|".join(keep) + "\n")
            for r in rows:
                if len(r) <= max(cols) or not r[cols[1]].strip():
                    continue
                if not height and elev is not None:
                    height = r[elev].strip()
                out.write("|".join(r[i].strip() for i in cols) + "\n")
                if r[cols[2]].strip() in BAD_CODES:
                    continue
                try:
                    t = dt.datetime.strptime(r[cols[0]].strip()[:16],
                                             "%Y-%m-%dT%H:%M")
                except ValueError:
                    continue
                # a reading counts for an hour when it is within 15 minutes
                if t.minute <= 15 or t.minute >= 45:
                    h = t.replace(minute=0) + dt.timedelta(hours=t.minute >= 45)
                    if h.year == year and h <= LAST_HOUR:
                        hours.add(h)
    os.remove(raw)
    return finish(small, 100 * len(hours) / hours_in(year), height)


def good(files):
    return all(f is not None and f[0] >= MIN_COVER for f in files)


def find_neighbours(pool, near, wanted):
    """Go through the nearest stations in order and keep the complete ones."""
    kept, near = [], near[:MAX_TRIES]
    while near and len(kept) < wanted:
        batch, near = near[:wanted - len(kept)], near[wanted - len(kept):]
        new = list(pool.map(lambda s: get_ghcnh(s[1], YEARS[-1]), batch))
        batch = [(s, f) for s, f in zip(batch, new) if good([f])]
        jobs = [(s[1], y) for s, _ in batch for y in YEARS[:-1]]
        old = list(pool.map(lambda j: get_ghcnh(*j), jobs))
        n = len(YEARS) - 1
        for i, (s, f) in enumerate(batch):
            files = old[i * n:(i + 1) * n] + [f]
            if good(files):
                kept.append((s, files))
    return kept


def same_neighbours(pool, stations, lat, lon):
    """The nearby stations of the first test that are complete in every year."""
    jobs = [(s[0], y) for s in stations for y in YEARS]
    files = list(pool.map(lambda j: get_ghcnh(*j), jobs))
    n = len(YEARS)
    return [((km(s[1], s[2], lat, lon), *s), files[i * n:(i + 1) * n])
            for i, s in enumerate(stations) if good(files[i * n:(i + 1) * n])]


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def table_text(chosen):
    table = io.StringIO()
    wr = csv.writer(table, lineterminator="\n")
    wr.writerow(["area", "station_id", "name", "lat", "lon", "elevation_m",
                 "km_to_uscrn"] + [f"hours_pct_{y}" for y in YEARS])
    for area, targets, kept in chosen:
        for (name, lat, lon, elev), files in targets:
            wr.writerow([area, name, "USCRN", lat, lon, elev, 0]
                        + [f[0] for f in files])
        for (d, sid, lat, lon, name), files in kept:
            wr.writerow([area, sid, name, lat, lon, files[0][1], round(d, 1)]
                        + [f[0] for f in files])
    return table.getvalue()


def later_text(later):
    """Percent of hours of the new locations, 2024 to 2026."""
    text = io.StringIO()
    wr = csv.writer(text, lineterminator="\n")
    wr.writerow(["area", "station_id"] + [f"hours_pct_{y}" for y in LATER])
    for area, stations in later.items():
        for i, (place, files) in enumerate(stations):
            wr.writerow([area, place[0] if i == 0 else place[1]]
                        + [f[0] if f else "" for f in files])
    return text.getvalue()


def pack(chosen, log, later):
    """Closed zip files with the data, and an open list without temperatures."""
    table, more = table_text(chosen), later_text(later)
    text = io.StringIO()
    wr = csv.writer(text, lineterminator="\n")
    wr.writerow(["order", "location", "kind", "result"])
    wr.writerows(log)
    first = [[("uscrn", f) for _, files in targets for f in files]
             + [("ghcnh", f) for _, files in kept for f in files]
             for _, targets, kept in chosen]
    second = [[("uscrn" if i == 0 else "ghcnh", f)
               for i, (_, files) in enumerate(stations) for f in files if f]
              for stations in later.values()]
    parts, sums = [], []
    for what, places in (("2021_2023", first), ("new_2024_2026", second)):
        z, number = None, 0
        for files in places:
            if z is None or z.fp.tell() > ZIP_MB * 1e6:
                if z:
                    z.close()
                number += 1
                parts.append(f"KEEP_CLOSED_{what}_part{number}.zip")
                z = zipfile.ZipFile(parts[-1], "w", zipfile.ZIP_DEFLATED,
                                    compresslevel=9)
                z.writestr("stations_chosen.csv", table)
                z.writestr("new_locations_2024_2026.csv", more)
                z.writestr("locations_log.csv", text.getvalue())
            for folder, f in files:
                name = f"{folder}/{os.path.basename(f[2])}"
                z.write(f[2], name)
                sums.append((parts[-1], name, os.path.getsize(f[2]), sha(f[2])))
        if z:
            z.close()
    check = io.StringIO()
    wr = csv.writer(check, lineterminator="\n")
    wr.writerow(["zip", "file", "bytes", "sha256"])
    wr.writerows([(p, "", os.path.getsize(p), sha(p)) for p in parts])
    wr.writerows(sums)
    with zipfile.ZipFile(LIST + ".part", "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("stations_chosen.csv", table)
        z.writestr("new_locations_2024_2026.csv", more)
        z.writestr("locations_log.csv", text.getvalue())
        z.writestr("checksums.csv", check.getvalue())
    os.replace(LIST + ".part", LIST)
    return parts


def weather(pool, old):
    """Extra weather columns of the 60 single-station locations, open years."""
    name = WEATHER
    if os.path.exists(name):
        print("   already there from the earlier run")
        return
    want = [t[0] for _, targets, _ in old if len(targets) == 1 for t in targets]
    jobs = [(n, y) for n in want for y in LATER]
    files = list(pool.map(lambda j: get_crn(*j), jobs))
    missing = [j for j, f in zip(jobs, files) if f is None]
    with zipfile.ZipFile(name + ".part", "w", zipfile.ZIP_DEFLATED,
                         compresslevel=9) as z:
        for f in files:
            if f:
                z.write(f[2], "uscrn/" + os.path.basename(f[2]))
    os.replace(name + ".part", name)
    print(f"   {len(jobs) - len(missing)} files ready"
          + (f", {len(missing)} missing" if missing else ""))


def main():
    if os.path.exists(LIST):
        print(f"This is already finished: {os.path.abspath(LIST)}")
        return
    for d in ("uscrn", "ghcnh"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)
    start = time.time()
    clock = lambda: f"({(time.time() - start) / 60:.0f} min)"
    old = old_locations()

    print("1. Station lists")
    a = os.path.join(OUT, "uscrn-stations.tsv")
    b = os.path.join(OUT, "ghcnh-station-list.txt")
    if not (fetch(f"{CRN}/stations.tsv", a)
            and fetch(f"{GHCNH}/doc/ghcnh-station-list.txt", b)):
        raise SystemExit("A NOAA station list has moved.")
    crn = read_crn_list(a)
    used = {t[0] for _, targets, _ in old for t in targets} | OKLAHOMA
    taken = {n[0] for _, _, near in old for n in near} | OKLAHOMA_NEAR
    # leave out stations used before, the airports of the other study, and the
    # USCRN stations themselves, which GHCNh lists again
    own = {s["own"] for s in crn}
    free = [s for s in read_ghcnh_list(b)
            if s[0] not in taken and s[0] not in own
            and not any(abs(s[1] - p[0]) < .05 and km(s[1], s[2], *p) < 3
                        for p in OTHER_STUDY)
            and not any(abs(s[1] - c["lat"]) < .02
                        and km(s[1], s[2], c["lat"], c["lon"]) < 1 for c in crn)]
    new = spread_order([s for s in crn if s["use"] and s["name"] not in used],
                       [(s["lat"], s["lon"]) for s in crn if s["name"] in used])
    print(f"   {len(old)} old locations, {len(new)} new ones to try, "
          f"{len(free)} other nearby stations")

    def nearest(lat, lon):
        near = sorted((km(g[1], g[2], lat, lon), *g) for g in free
                      if g[0] not in taken and abs(g[1] - lat) < 1.5)
        return [g for g in near if g[0] <= MAX_KM]

    chosen, log, later = [], [], {}
    with ThreadPoolExecutor(max_workers=AT_ONCE) as pool:
        print("2. Weather columns for 2024 to 2026 (open data)")
        weather(pool, old)

        print(f"3. 2021 to 2023 for the {len(old)} old locations (slow part)")
        for number, (area, targets, stations) in enumerate(old, 1):
            jobs = [(t[0], y) for t in targets for y in YEARS]
            files = list(pool.map(lambda j: get_crn(*j), jobs))
            n = len(YEARS)
            ready = [(t, files[i * n:(i + 1) * n]) for i, t in enumerate(targets)
                     if good(files[i * n:(i + 1) * n])]
            if not ready:
                log.append((number, area, "old", "left out: USCRN data incomplete"))
                print(f"   {number:3d} of {len(old)}  {area}: USCRN data incomplete")
                continue
            lat, lon = targets[0][1], targets[0][2]
            kept = same_neighbours(pool, stations, lat, lon)
            same = len(kept)
            if same < NEIGHBOURS:
                more = find_neighbours(pool, nearest(lat, lon), NEIGHBOURS - same)
                taken.update(k[0][1] for k in more)
                kept += more
            kept.sort(key=lambda k: k[0][0])
            chosen.append((area, ready, kept))
            log.append((number, area, "old", f"{len(kept)} neighbours, {same} of "
                        f"them from the first test"))
            print(f"   {number:3d} of {len(old)}  {area}: {len(kept)} neighbours, "
                  f"{same} the same  {clock()}")

        if NEW_LOCATIONS:
            print(f"4. {len(new)} locations that were not used before")
            for number, s in enumerate(new, 1):
                tell = f"   {number:3d} of {len(new)}  {s['name']}: "
                files = list(pool.map(lambda y: get_crn(s["name"], y), YEARS))
                if not good(files):
                    log.append((number, s["name"], "new",
                                "skipped: USCRN data incomplete"))
                    print(tell + "skipped, USCRN data incomplete")
                    continue
                kept = find_neighbours(pool, nearest(s["lat"], s["lon"]),
                                       NEIGHBOURS)
                if len(kept) < MIN_NEIGHBOURS:
                    log.append((number, s["name"], "new", "skipped: only "
                                f"{len(kept)} complete neighbours"))
                    print(tell + f"skipped, only {len(kept)} complete neighbours")
                    continue
                taken.update(k[0][1] for k in kept)
                place = (s["name"], s["lat"], s["lon"], s["elev"])
                chosen.append((s["name"], [(place, files)], kept))
                f1 = list(pool.map(lambda y: get_crn(s["name"], y), LATER))
                jobs = [(k[0][1], y) for k in kept for y in LATER]
                f2 = list(pool.map(lambda j: get_ghcnh(*j), jobs))
                n = len(LATER)
                later[s["name"]] = [(place, f1)] + [
                    (k[0], f2[i * n:(i + 1) * n]) for i, k in enumerate(kept)]
                log.append((number, s["name"], "new", f"{len(kept)} neighbours"))
                print(tell + f"{len(kept)} neighbours  {clock()}")
    if not chosen:
        raise SystemExit("No location was complete.")

    print("5. Packing the zip files")
    parts = pack(chosen, log, later)
    n_new = sum(r[2] == "new" and not r[3].startswith("skipped") for r in log)
    print(f"\nDone. {len(chosen) - n_new} old and {n_new} new locations.")
    print("\nLists without temperatures of the second test, and the weather columns:")
    for p in (LIST, WEATHER):
        print(f"  {os.path.abspath(p)} ({os.path.getsize(p) / 1e6:.1f} MB)")
    print("\nData files of the second test:")
    for p in parts:
        print(f"  {os.path.abspath(p)} ({os.path.getsize(p) / 1e6:.1f} MB)")


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        sys.exit("\nStopped. Run it again to continue.")
