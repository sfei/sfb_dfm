#!/usr/bin/env python
import time
import datetime
import requests

# Patch importlib_metadata so older versions accept the `group=` keyword
# required by this environment's dask/xarray installation when writing NetCDF files.  
import importlib_metadata

_orig_entry_points = importlib_metadata.entry_points

def _patched_entry_points(**params):
    eps = _orig_entry_points()
    if "group" in params:
        return eps.get(params["group"], [])
    return eps

importlib_metadata.entry_points = _patched_entry_points

import numpy as np
import xarray as xr

## Configuration  

appKey = '98b9b76d-2ce5-4210-b4ae-9274524ad28a'
url = "https://et.water.ca.gov/StationWeb/GetDataByStationNumber"

# requested hourly CIMIS data items (kebab-case).  
DEFAULT_FIELDS = [
    'hly-air-tmp', 'hly-asce-eto', 'hly-net-rad',
    'hly-precip', 'hly-rel-hum', 'hly-res-wind',
    'hly-sol-rad', 'hly-wind-dir', 'hly-wind-spd',
]


def to_pascal_case(kebab_name):
    # Converts API query names (e.g., 'hly-asce-eto') to JSON response keys ('HlyAsceEto'). 
    return ''.join(word.capitalize() for word in kebab_name.split('-'))


def cimis_json_to_xr(data, fields):
    # Parses the CIMIS REST API JSON payload into an xarray Dataset indexed by Date. 
    df = xr.Dataset()

    data2 = data['Data']['Providers'][0]

    # Store provider-level metadata as Dataset attributes.  # ADDED BY GEMINI
    df.attrs['data_owner'] = data2['Owner']
    df.attrs['station_type'] = data2['Type']
    df.attrs['service_name'] = data2['Name']

    records = data2['Records']

    if len(records) == 0:
        print("No data")
        return None

    df['Date'] = (('Date',), ["%s %s" % (rec['Date'], rec['Hour'])
                              for rec in records])

    def cnv(s):
        # Safely convert numeric strings to floats, falling back to NaN for missing values.  
        try:
            return float(s)
        except (ValueError, TypeError):
            return np.nan

    # Extract each requested field's value, QC flag, and unit string. 
    for kebab_field in fields:
        field = to_pascal_case(kebab_field)
        qc, value = zip(*[(rec[field]['Qc'], cnv(rec[field]['Value']))
                          for rec in records])
        df[field] = (('Date',), np.array(value))
        df[field + '_qc'] = (('Date',), np.array(qc))
        df[field].attrs['units'] = records[0][field]['Unit']

    df.attrs['station_num'] = int(records[0]['Station'])

    return df


def cimis_fetch_station_metadata(station, df=None):
    # Fetches station metadata (elevation, coordinates, active status) and attaches it to df.attrs. 
    df = df if df is not None else xr.Dataset()

    headers = {
        "Ocp-Apim-Subscription-Key": appKey,
        "Accept": "application/json",
    }
    req = requests.get(
        "https://et.water.ca.gov/StationWeb/GetStationByStationNumber",
        headers=headers,
        params={"stationNbr": station},
    )
    req.raise_for_status()
    station_meta = req.json()

    # Add station metadata to attrs:
    stn = station_meta['Stations'][0]

    df.attrs['elevation'] = float(stn['Elevation'])
    df.attrs['is_active'] = stn['IsActive']
    df.attrs['station_name'] = stn['Name']
    df.attrs['latitude'] = float(stn['HmsLatitude'].split('/')[1])
    df.attrs['longitude'] = float(stn['HmsLongitude'].split('/')[1])
    return df


def cimis_fetch_to_xr(stations, start_date, end_date, fields=None, station_meta=True):
    # Queries the CIMIS REST API for the given station(s) and date range, returning an xarray Dataset. 
    if fields is None:
        fields = DEFAULT_FIELDS

    # Normalize a single station ID into a list of strings. 
    if isinstance(stations, (int, str)):
        stations = [stations]
    stations = [str(s) for s in stations]

    # Subscription key must be passed in the HTTP header for the new REST API. 
    headers = {
        "Ocp-Apim-Subscription-Key": appKey,
        "Accept": "application/json",
    }

    params = {
        "stationNbrs": ",".join(stations),  # e.g., "171" for Union City
        "startDate": start_date,            # "yyyy-mm-dd"
        "endDate": end_date,                # "yyyy-mm-dd"
        "unitOfMeasure": "M",               # 'M' for metric, 'E' for English
        "isHourly": "true",                 # 'false' for daily, 'true' for hourly
        "dataItems": ",".join(fields),
    }

    req = requests.get(url, headers=headers, params=params)
    req.raise_for_status()  # Fail loudly on HTTP errors 

    df = cimis_json_to_xr(req.json(), fields)

    if station_meta:
        if len(stations) != 1:
            print("Can only record station metadata for a single station")
        else:
            cimis_fetch_station_metadata(stations[0], df=df)

    return df


## Main execution  

# 2/5/2001 is start of record for Union City (Station 171)
start_date = '2024-07-01'
end_date = '2025-11-01'
span_days = 30

# Build non-overlapping date windows of length `span_days` to stay within API limits.  
ts = np.datetime64(start_date, 'D')
te = np.datetime64(end_date, 'D')
t1 = ts
time_windows = []
while t1 <= te:
    t2 = min(t1 + np.timedelta64(span_days, 'D'), te)
    time_windows.append((t1, t2))
    t1 = t2 + np.timedelta64(1, 'D')  # move past t2 so boundary days aren't duplicated

# Fetch each chunk sequentially and collect non-empty Datasets in chronological order. 
dfs = []
for win_start, win_end in time_windows:
    print(f"Fetching {win_start} to {win_end}")
    df = cimis_fetch_to_xr(171, win_start, win_end, station_meta=False)
    if df is not None:
        dfs.append(df)
    print("Delay...")
    time.sleep(1.5)  # pause between requests to be polite to the CIMIS server 
    print("Done")

# Combine all fetched chunks along the Date dimension.  
df_full = xr.concat(dfs, dim='Date')

# Convert CIMIS timestamps to Python datetimes, handling midnight encoded as '2400'. 
dates = [
    datetime.datetime.strptime(s.replace('2400', '0000'), '%Y-%m-%d %H%M')
    + datetime.timedelta(days=int(s.endswith('2400')))
    for s in df_full.Date.values
]
df_full['time'] = (('Date',), dates)

# Write the combined dataset to a NetCDF file. 
df_full.to_netcdf('union_city-hourly.nc')