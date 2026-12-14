import re
import pprint

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.vizier import Vizier
import astropy.units as u
from astropy.coordinates import SkyCoord
from astroquery.alma import Alma
from astroquery.ipac.ned import Ned
from astroquery.simbad import Simbad

def get_nearby_spirals(limit_distance):
    """
    Extract and return only 'spiral galaxies' within the specified distance from the Cosmicflows-3 catalog.
    """
    print(f"Searching for galaxies of the distance less than {limit_distance} Mpc...")
    
    v = Vizier(columns=['**'], row_limit=-1)

    # Cosmicflows-3 (J/AJ/152/50/cf3)
    # Retrieved columns: Name, d (distance), Ty (morphology type)
    catalogs = v.query_constraints(catalog="J/AJ/152/50/table3", cache=False)
    
    if not catalogs:
        return {}

    df = catalogs[0].to_pandas()
    ra_list = df['RAJ2000'].astype(str).tolist()
    dec_list = df['DEJ2000'].astype(str).tolist()
    coords = SkyCoord(ra_list, dec_list, unit=(u.hourangle, u.deg))
    df['RAJ2000'] = coords.ra.deg
    df['DEJ2000'] = coords.dec.deg
    df['Abs_Bmag'] = df['Bmag'] - df['Ab'] - df['DM']
    # df.info()
    # col = df.columns
    # print(col)
    
    # Filtering conditions
    # 1. Distance is within limit_distance
    # Exclude NaN data
    df_spirals = df[
        (df['Dist'] <= limit_distance) &
        (df['DEJ2000'] <= 47.0) &
        (df['Abs_Bmag'] < -18.0)
    ].copy()
    
    # Sort by distance
    df_spirals = df_spirals.sort_values(by='Dist')

    # Convert to dictionary
    galaxy_dict = {}
    for _, row in df_spirals.iterrows():
        name = row['Name']
        # print(name)
        if isinstance(name, bytes):
            name = name.decode('utf-8')
        galaxy_dict[name] = round(row['Dist'], 3)
        
    return galaxy_dict

def get_redshift_from_ned(source_name):
    """
    Search for the specified object name in NED and return the redshift (z).
    Returns 0.0 if not found.
    """
    print(f"Fetching redshift for '{source_name}' from NED...")
    try:
        result_table = Ned.query_object(source_name)
        # Get Redshift column from result table
        if 'Redshift' in result_table.columns:
            # Handle masked (missing) values
            z_val = result_table['Redshift'][0]
            if np.ma.is_masked(z_val) or np.isnan(z_val):
                print(f" -> Warning: Object found in NED but Redshift is missing. Using z=0.0")
                return 0.0
            print(f" -> Retrieved z = {z_val:.6f}")
            return float(z_val)
    except Exception as e:
        print(f" -> NED query failed or object not found: {e}")
    
    print(" -> Using default z = 0.0")
    return 0.0

def parse_frequency_support(freq_support_str):
    """
    Parses ALMA frequency_support string (e.g., "[100.1..101.2GHz, ...]")
    and returns a list of (min_freq, max_freq).
    """
    ranges = []
    # Extract numerical parts and ranges excluding UOM using regex
    # String format is like "[89.50..90.10GHz, 91.20..92.00GHz]"
    pattern = r"([\d\.]+)\.\.([\d\.]+)\s*GHz"
    matches = re.findall(pattern, freq_support_str)
    
    for start, end in matches:
        ranges.append((float(start), float(end)))
    
    return ranges

def check_co_data(source_name, redshift=0.0):
    """
    Search for data containing CO(1-0) or CO(2-1) for the specified object.
    
    Args:
        source_name (str): Object name (e.g., "NGC 253")
        redshift (float): Redshift (e.g., 0.000811)
        
    Returns:
        dict: List of found projects
    """
    print(f"Searching for {source_name} (z={redshift})...")
    
    # 1. Calculate observed frequencies
    obs_freq_10 = FREQ_CO_1_0 / (1 + redshift)
    obs_freq_21 = FREQ_CO_2_1 / (1 + redshift)
    
    print(f"Target Observed Freqs -> CO(1-0): {obs_freq_10:.4f} GHz, CO(2-1): {obs_freq_21:.4f} GHz")

    # 2. Query ALMA Archive
    # Can filter by public data only (public=True), science observation only (science=True), etc.
    try:
        results = Alma.query_object(source_name, public=True)
    except Exception as e:
        print(f"Query failed: {e}")
        return {}, ""

    if len(results) == 0:
        print("No ALMA data found for this source.")
        return {}, source_name

    # Set to store results (for deduplication)
    hits = {
        'CO(1-0)': set(),
        'CO(2-1)': set()
    }

    # 3. Check frequency coverage of each observation data
    for row in results:
        # Observed frequency ranges are stored as strings in 'frequency_support' column
        freq_str = row['frequency_support']
        if not freq_str:
            continue
            
        freq_ranges = parse_frequency_support(freq_str)
        member_uid = row['member_ous_uid']
        project_code = row['proposal_id']
        
        # Check each spectral window
        for f_min, f_max in freq_ranges:
            # Check CO(1-0)
            if f_min <= obs_freq_10 <= f_max:
                hits['CO(1-0)'].add(f"{project_code} : {member_uid}")
            
            # Check CO(2-1)
            if f_min <= obs_freq_21 <= f_max:
                hits['CO(2-1)'].add(f"{project_code} : {member_uid}")

    return hits, ""


# --- Execution ---
# Rest frequencies (GHz)
FREQ_CO_1_0 = 115.27120
FREQ_CO_2_1 = 230.53800
limit_distance = 5.0  # Mpc
# --- Execution ---

try:
    spirals = get_nearby_spirals(limit_distance)
    # print(spirals)
    print(f"The number of galaxies: {len(spirals)}")
    
    # Display top 10
    print("\n--- The list of galaxies ---")
    name_list = []
    for name, dist in list(spirals.items()):
        name_list.append(name)
        print(f"{name}: {dist} Mpc")
        
except Exception as e:
    print(f"Error: {e}")
    # Recommended to use manual list if astroquery is not available
    print("If astroquery cannot be executed, please use the 'nearby_spirals' dictionary above.")

name_no_co = []
name_no_alma = []
for name in name_list:    
    # Query AGC 20535
    custom_simbad = Simbad()
    custom_simbad.add_votable_fields('ids') # If you also want to get the full ID list
    result = custom_simbad.query_object(name)

    # Display results
    if result is not None:
        # Get 'Main ID' defined by SIMBAD
        try: 
            name = result['main_id'][0]
        except IndexError:
            continue
        if isinstance(name, str):
            name = name.removeprefix("NAME ")
        # print(f"Main ID: {name}") 
        
        # # Example searching for name containing 'NGC' from full ID list just in case
        # ids = Simbad.query_objectids(name)
        # ngc_name = [x for x in ids['ID'] if 'NGC' in x]
        # print(f"NGC Name: {ngc_name[0]}")
    else:
        print("Object not found.")

    print(f"\n--- Start Search Results ({name}) ---")
    z = get_redshift_from_ned(name)
    found_data, no_alma = check_co_data(name, redshift=z)
    name_no_alma.append(no_alma)
    try:
        if found_data['CO(1-0)']:
            print(f"Found {len(found_data['CO(1-0)'])} datasets covering CO(1-0):")
            for item in list(found_data['CO(1-0)'])[:]:
                print(f" - {item}")
        else:
            print("No CO(1-0) data found.")

        if found_data['CO(2-1)']:
            print(f"Found {len(found_data['CO(2-1)'])} datasets covering CO(2-1):")
            for item in list(found_data['CO(2-1)'])[:]:
                print(f" - {item}")
        else:
            print("No CO(2-1) data found.")

        if not found_data.get('CO(1-0)') and not found_data.get('CO(2-1)'):
            name_no_co.append(name)
            print(f"MISSING BOTH: {name}")

    except Exception as e:
        pass
    print(f"--- End Search Results ({name}) ---")
print(name_no_co)
name_no_alma = list(filter(None, name_no_alma))
print(name_no_alma)
