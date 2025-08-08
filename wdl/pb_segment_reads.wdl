# Read segmentation workflow for single-cell-Iso-Seq (and other future apps)

version 1.0

task parse_sample_info {
  input {
    File ccs_xml
    String log_level = "INFO"
  }
  command <<<
    set -e
    python3 <<EOF
import json
import os.path as op
import sys
from pbcore.io import ConsensusReadSet

def parse_xml(xml_file):
    """Parse PacBio ConsensusReadSet XML file and extract metadata using pbcore"""
    try:
        # Load the ConsensusReadSet with skipCounts=True to avoid BAM file dependency
        consensus_readset = ConsensusReadSet(xml_file, skipCounts=True)
        
        # Get the metadata record
        metadata_record = consensus_readset.metadata
        
        # Extract data directly from the metadata record
        pbmeta_data = {}
        ins_id = None
        
        # Access Collections directly
        if hasattr(metadata_record, 'collections') and metadata_record.collections:
            for collection in metadata_record.collections:
                # Extract RunDetails
                if hasattr(collection, 'runDetails') and collection.runDetails:
                    pbmeta_data['RunDetails'] = {
                        'Name': collection.runDetails.name if hasattr(collection.runDetails, 'name') else None
                    }
                    # Extract ins_id from RunDetails.Name
                    ins_id = collection.runDetails.name if hasattr(collection.runDetails, 'name') else None
                
                # Extract WellSample
                if hasattr(collection, 'wellSample') and collection.wellSample:
                    well_sample = collection.wellSample
                    
                    pbmeta_data['WellSample'] = {
                        'Name': well_sample.name if hasattr(well_sample, 'name') else None,
                        'CreatedAt': well_sample.createdAt if hasattr(well_sample, 'createdAt') else None,
                        'ModifiedAt': well_sample.modifiedAt if hasattr(well_sample, 'modifiedAt') else None,
                        'WellName': well_sample.wellName if hasattr(well_sample, 'wellName') else None
                    }
                    
                    # Check if wellSample has bioSamples
                    if hasattr(well_sample, 'bioSamples') and well_sample.bioSamples:
                        for bio_sample in well_sample.bioSamples:
                            if hasattr(bio_sample, 'DNABarcodes') and bio_sample.DNABarcodes:
                                for dna_barcode in bio_sample.DNABarcodes:
                                    pbmeta_data['DNABarcode'] = {
                                        'Name': dna_barcode.name if hasattr(dna_barcode, 'name') else None,
                                        'UniqueId': dna_barcode.uniqueId if hasattr(dna_barcode, 'uniqueId') else None
                                    }
                
                # Extract SMRTLink version from ComponentVersions
                if hasattr(collection, 'componentVersions') and collection.componentVersions:
                    print(f"Found componentVersions: {len(collection.componentVersions)} items", file=sys.stderr)
                    for i, version_info in enumerate(collection.componentVersions):
                        print(f"VersionInfo {i}: {version_info}", file=sys.stderr)
                        
                        # Try different ways to access name and version
                        name = None
                        version = None
                        
                        # Method 1: Direct attribute access
                        if hasattr(version_info, 'name'):
                            name = version_info.name
                        elif hasattr(version_info, 'Name'):
                            name = version_info.Name
                        
                        if hasattr(version_info, 'version'):
                            version = version_info.version
                        elif hasattr(version_info, 'Version'):
                            version = version_info.Version
                        
                        print(f"  Name: {name}, Version: {version}", file=sys.stderr)
                        
                        # Check for smrtlink component
                        if name and name.lower() == 'smrtlink':
                            pbmeta_data['SMRTLinkVersion'] = {
                                'Name': name,
                                'Version': version
                            }
                            print(f"Found SMRTLink version: {pbmeta_data['SMRTLinkVersion']}", file=sys.stderr)
                            break
                else:
                    print("No componentVersions found in collection", file=sys.stderr)
        
        # Add ins_id to the output
        if ins_id:
            pbmeta_data['ins_id'] = ins_id
        
        return pbmeta_data
        
    except Exception as e:
        print(f"Error parsing XML file: {e}", file=sys.stderr)
        return None

# Parse the XML file
xml_file = "~{ccs_xml}"

if not op.exists(xml_file):
    print(f"Error: File {xml_file} does not exist", file=sys.stderr)
    sys.exit(1)

# Parse the XML file
pbmeta_data = parse_xml(xml_file)

if pbmeta_data:
    # Output as JSON
    json.dump(pbmeta_data, open('sample_info.json', 'w'), indent=2, ensure_ascii=False)
    print(f"Successfully extracted ins_id: {pbmeta_data.get('ins_id', 'Not found')}", file=sys.stderr)
else:
    print("Failed to parse XML file", file=sys.stderr)
    sys.exit(1)
EOF
  >>>
  runtime {
    cpu: 1
    memory: "1GB"
  }
  output {
    File sample_info = "sample_info.json"
  }
}

task combine_sample_info {
  input {
    File sample_info_json
    String api_key = "Initial0)"
    String api_url = "https://api.psomagen.com/api/private/ngsOrd/getInsPlateInfo"
    String log_level = "INFO"
  }
  command <<<
    set -e
    python3 <<EOF
import json
import os.path as op
import sys
import re
import subprocess
import requests

def get_lims_info(ins_id, api_key, api_url):
    """
    Function to get LIMS information from API
    """
    try:
        # Prepare the API request
        headers = {
            'accept': 'application/json',
            'x-api-key': api_key,
            'Content-Type': 'application/json;charset=UTF-8'
        }
        
        data = {
            "insId": ins_id
        }
        
        # Make the API call
        print(f"Making API call to {api_url} with insId: {ins_id}", file=sys.stderr)
        print(f"Headers: {headers}", file=sys.stderr)
        print(f"Data: {data}", file=sys.stderr)
        
        # Suppress SSL warnings
        import urllib3
        urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)
        
        response = requests.post(api_url, headers=headers, json=data, verify=False, timeout=30)
        
        print(f"Response status code: {response.status_code}", file=sys.stderr)
        print(f"Response headers: {dict(response.headers)}", file=sys.stderr)
        
        if response.status_code == 200:
            try:
                result = response.json()
                print(f"API call successful", file=sys.stderr)
                print(f"Response type: {type(result)}", file=sys.stderr)
                print(f"Response structure: {list(result.keys()) if isinstance(result, dict) else 'Not a dict'}", file=sys.stderr)
                print(f"Full response: {json.dumps(result, indent=2)}", file=sys.stderr)
                return result
            except json.JSONDecodeError as e:
                print(f"JSON decode error: {e}", file=sys.stderr)
                print(f"Response text: {response.text}", file=sys.stderr)
                return None
        else:
            print(f"API call failed with status code: {response.status_code}", file=sys.stderr)
            print(f"Response text: {response.text}", file=sys.stderr)
            return None
            
    except requests.exceptions.RequestException as e:
        print(f"Request exception: {e}", file=sys.stderr)
        return None
    except Exception as e:
        print(f"Unexpected error in API call: {e}", file=sys.stderr)
        import traceback
        traceback.print_exc(file=sys.stderr)
        return None

def extract_index_ids(dna_barcode_name):
    """Extract both indexIds from DNABarcode.Name format '{indexId}--{indexId}'"""
    if not dna_barcode_name:
        return None, None
    
    # Pattern to match {indexId}--{indexId}
    pattern = r'^([^-]+)--([^-]+)$'
    match = re.match(pattern, dna_barcode_name)
    
    if match:
        return match.group(1), match.group(2)
    return None, None

def combine_data(sample_info_file, api_key, api_url):
    """Combine sample info and LIMS data into unified JSON"""
    try:
        # Read sample info
        with open(sample_info_file, 'r') as f:
            sample_info = json.load(f)
        
        # Extract ins_id from sample info
        ins_id = sample_info.get('ins_id')
        if not ins_id:
            print("Error: ins_id not found in sample_info.json", file=sys.stderr)
            return None
        
        print(f"Using extracted ins_id: {ins_id}", file=sys.stderr)
        
        # Get LIMS data from API
        lims_response = get_lims_info(ins_id, api_key, api_url)
        if not lims_response:
            print("Error: Failed to get LIMS data from API", file=sys.stderr)
            return None
        
        print(f"LIMS response received: {type(lims_response)}", file=sys.stderr)
        
        # Check if API response has error
        if lims_response.get("error"):
            print(f"API returned error: {lims_response['error']}", file=sys.stderr)
            return None
        
        # Extract data array from API response
        lims_data_array = lims_response.get("data", [])
        print(f"Data array extracted: {type(lims_data_array)}, length: {len(lims_data_array) if isinstance(lims_data_array, list) else 'N/A'}", file=sys.stderr)
        
        if not lims_data_array:
            print("Error: No data found in API response", file=sys.stderr)
            print(f"Available keys in response: {list(lims_response.keys()) if isinstance(lims_response, dict) else 'Not a dict'}", file=sys.stderr)
            return None
        
        # Convert array to dictionary format for easier processing
        lims_data = {}
        for i, item in enumerate(lims_data_array):
            print(f"Processing item {i}: {item}", file=sys.stderr)
            index_id = item.get("indexId")
            if index_id:
                lims_data[index_id] = item
                print(f"Added item with indexId: {index_id}", file=sys.stderr)
            else:
                print(f"Item {i} has no indexId: {item}", file=sys.stderr)
        
        print(f"Total items with indexId: {len(lims_data)}", file=sys.stderr)
        
        # Extract run name from sample info
        run_name = sample_info.get('RunDetails', {}).get('Name')
        if not run_name:
            print("Error: RunDetails.Name not found in sample_info.json", file=sys.stderr)
            return None
        
        # Extract both indexIds from DNABarcode
        dna_barcode_name = sample_info.get('DNABarcode', {}).get('Name')
        index_id_1, index_id_2 = extract_index_ids(dna_barcode_name)
        
        if not index_id_1 and not index_id_2:
            print(f"Error: Could not extract indexIds from DNABarcode.Name: {dna_barcode_name}", file=sys.stderr)
            return None
        
        print(f"Extracted indexIds: {index_id_1}, {index_id_2}", file=sys.stderr)
        
        # Create unified structure
        unified_data = {
            "runId": lims_data_array[0].get("runId", "") if lims_data_array else "",
            "data": {}
        }
        
        # Find matching sample in LIMS data - check if either indexId matches
        sample_found = False
        for index_id, sample_data in lims_data.items():
            if index_id == index_id_1 or index_id == index_id_2:
                # Add sample info to the LIMS data
                sample_data.update({
                    "RunDetails": sample_info.get("RunDetails", {}),
                    "WellSample": sample_info.get("WellSample", {}),
                    "DNABarcode": sample_info.get("DNABarcode", {}),
                    "SMRTLinkVersion": sample_info.get("SMRTLinkVersion", {}),
                    "MatchedIndexId": index_id
                })
                unified_data["data"][index_id] = sample_data
                sample_found = True
                print(f"Found matching sample: {index_id} with indexId: {index_id}", file=sys.stderr)
                break
        
        if not sample_found:
            print(f"Warning: No matching sample found for indexIds: {index_id_1}, {index_id_2}", file=sys.stderr)
            # Create a new entry with the sample info
            primary_index_id = index_id_1 if index_id_1 else index_id_2
            unified_data["data"][primary_index_id] = {
                "indexId": primary_index_id,
                "RunDetails": sample_info.get("RunDetails", {}),
                "WellSample": sample_info.get("WellSample", {}),
                "DNABarcode": sample_info.get("DNABarcode", {}),
                "SMRTLinkVersion": sample_info.get("SMRTLinkVersion", {}),
                "AvailableIndexIds": [id for id in [index_id_1, index_id_2] if id]
            }
        
        return unified_data
        
    except Exception as e:
        print(f"Error combining data: {e}", file=sys.stderr)
        return None

# Main execution
sample_info_file = "~{sample_info_json}"
api_key = "~{api_key}"
api_url = "~{api_url}"

if not op.exists(sample_info_file):
    print(f"Error: File {sample_info_file} does not exist", file=sys.stderr)
    sys.exit(1)

# Combine the data
unified_data = combine_data(sample_info_file, api_key, api_url)

if unified_data:
    # Output unified JSON
    json.dump(unified_data, open('unified_sample_info.json', 'w'), indent=2, ensure_ascii=False)
    print("Successfully created unified_sample_info.json")
else:
    print("Failed to combine data", file=sys.stderr)
    sys.exit(1)
EOF
  >>>
  runtime {
    cpu: 1
    memory: "1GB"
  }
  output {
    File unified_info = "unified_sample_info.json"
  }
}

task create_config_file {
  input {
    File unified_info_json
    String log_level = "INFO"
  }
  command <<<
    set -e
    python3 <<EOF
import json
import os.path as op
import sys

def create_config_file(unified_info_file):
    """Create config_pre.txt.QC file from unified JSON data"""
    try:
        # Read unified info
        with open(unified_info_file, 'r') as f:
            unified_data = json.load(f)
        
        # Get the first (and should be only) sample from the data
        sample_data = None
        for sample_key, data in unified_data.get("data", {}).items():
            sample_data = data
            break
        
        if not sample_data:
            print("Error: No sample data found in unified JSON", file=sys.stderr)
            return None
        
        # Extract required information
        run_id = unified_data.get("runId", "")
        cell = sample_data.get("cell", "")
        order_number = sample_data.get("orderNo", "")
        lib_type = sample_data.get("libType", "")
        run_type = sample_data.get("runType", "")
        
        # Get SMRTLink version from sample data
        smrtlink_version = sample_data.get("SMRTLinkVersion", {}).get("Version", "25.2.0.266456")
        

        # Analysis type (hardcoded for now, could be made configurable)
        analysis = "RawData"
        
        # Create config content
        config_content = f"""input\t-\t-\t{run_id}\t{cell}
smrtlink_ver\t{smrtlink_version}
order_number\t{order_number}
lib_type\t{lib_type.lower()}
multiplexing\t{run_type}
analysis\t{analysis}"""
        
        return config_content
        
    except Exception as e:
        print(f"Error creating config file: {e}", file=sys.stderr)
        return None

# Main execution
unified_info_file = "~{unified_info_json}"

if not op.exists(unified_info_file):
    print(f"Error: File {unified_info_file} does not exist", file=sys.stderr)
    sys.exit(1)

# Create config content
config_content = create_config_file(unified_info_file)

if config_content:
    # Write config file
    with open('config_pre.txt.QC', 'w') as f:
        f.write(config_content)
    print("Successfully created config_pre.txt.QC")
else:
    print("Failed to create config file", file=sys.stderr)
    sys.exit(1)
EOF
  >>>
  runtime {
    cpu: 1
    memory: "1GB"
  }
  output {
    File config_file = "config_pre.txt.QC"
  }
}

task prepare_inputs {
  input {
    File ccs_xml
    File? eid_barcode
    File? adapters_fasta

    Int nproc = 1
    String log_level = "INFO"
  }
  String prefix = "segmented"
  command <<<
    set -e
    python3 <<EOF
    import os.path
    import sys
    from pbcore.io import BarcodeSet, ConsensusReadSet
    from pbcommand.models.common import PacBioAlarm
    if len("~{adapters_fasta}") > 0:
      os.symlink(os.path.realpath("~{adapters_fasta}"), "adapters.fasta")
    elif len("~{eid_barcode}") > 0:
      bcs = BarcodeSet(os.path.realpath("~{eid_barcode}"))
      os.symlink(bcs.externalResources[0].resourceId, "adapters.fasta")
    else:
      PacBioAlarm.dump_error(
        "alarms.json",
        "Either a BarcodeSet XML or an adapters FASTA is required"
        "MissingAdaptersError",
        "ERROR")
      sys.exit(1)
    ccs = ConsensusReadSet(os.path.realpath("~{ccs_xml}"), trustCounts=True)
    for i, resource in enumerate(ccs.externalResources, start=1):
      # we can get away with skipCounts=True here because skera doesn't care
      chunk = ConsensusReadSet(resource.resourceId, skipCounts=True)
      chunk.write(f"chunk.{i}.consensusreadset.xml")
    EOF
  >>>
  runtime {
    cpu: 1
    # not loading CCS BAM indexes keeps this low
    memory: "1GB"
  }
  output {
    File adapters = "adapters.fasta"
    Array[File] chunks = glob("chunk.*.consensusreadset.xml")
  }
}

task skera {
  input {
    File ccs_xml
    File adapters_fasta
    Int base_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
  }
  String prefix = "segmented"
  command <<<
    set -e
    skera split \
      --log-level ~{log_level} \
      --log-file skera.log \
      --alarms alarms.json \
      -j ~{nproc} \
      $(readlink -f "~{ccs_xml}") \
      "~{adapters_fasta}" \
      "~{prefix}.consensusreadset.xml"
    echo "`pwd`/~{prefix}.bam" > bam.fofn
    echo "`pwd`/~{prefix}.non_passing.bam" > non_passing_bam.fofn
  >>>
  # usually much less than this, but can get >500M when highly parallel
  Int total_mem_mb = base_memory_mb + 4096
  runtime {
    cpu: nproc
    memory: "${total_mem_mb}MB"
  }
  output {
    File segmented = "${prefix}.consensusreadset.xml"
    File read_lengths_csv = "${prefix}.read_lengths.csv"
    File ligations_csv = "${prefix}.ligations.csv"
    File report = "${prefix}.summary.json"
    String segmented_bam_fn = read_string("bam.fofn")
    String non_passing_bam_fn = read_string("non_passing_bam.fofn")
    File? alarms = "alarms.json"
  }
}

task gather_sreads {
  input {
    File eid_ccs
    Array[File] segmented
    Int base_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
  }
  command {
    set -e

    python3 -m pbcoretools.tasks.gather_segmented_reads \
      --log-level DEBUG \
      --log-file gather_segmented_reads.log \
      segmented.consensusreadset.xml \
      `readlink -f ${eid_ccs}` \
      ${sep=" " segmented}

    python3 -m pbcoretools.tasks.memory.get_dataset_size \
      --skip-counts \
      segmented.consensusreadset.xml
  }
  Int total_mem_mb = base_memory_mb + 1024
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    File gathered = "segmented.consensusreadset.xml"
    File num_records_txt = "numrecords.txt"
  }
}

task pbreports_read_segmentation {
  input {
    File segmented
    File adapters_fasta
    # This task also gathers the remaining chunked outputs
    Array[File] skera_report
    Array[File] read_lengths_csv
    Array[File] ligations_csv
    # this is required for memory allocation
    Int number_of_sreads_m
    Int base_memory_mb = 0

    Int nproc = 1
    String log_level = "INFO"
  }
  command {
    set -e

    python3 -m pbreports.tasks.gather_skera_reports \
      --log-level DEBUG \
      --log-file gather_skara_outputs.log \
      skera_summary.report.json \
      ${sep=" " skera_report}

    python3 -m pbcoretools.tasks.gather \
      --log-level DEBUG \
      --log-file gather_read_lengths_csv.log \
      segmented.read_lengths.csv ${sep=" " read_lengths_csv}
    gzip segmented.read_lengths.csv

    python3 -m pbcoretools.tasks.gather \
      --log-level DEBUG \
      --log-file gather_ligations_csv.log \
      segmented.ligations.csv ${sep=" " ligations_csv}

    python3 -m pbreports.report.read_segmentation \
      --log-level ${log_level} \
      --log-file pbreports.log \
      `readlink -f ${segmented}` \
      ${adapters_fasta} \
      skera_summary.report.json \
      segmented.read_lengths.csv.gz \
      segmented.ligations.csv \
      read_segmentation.report.json
  }
  # this is dominated by reading segmented.read_lengths.csv into a Pandas
  # dataframe, which contains 4 integers per S-read, but we use shorter types
  # internally to cut down memory overhead
  Int SCALE_FACTOR = 40
  Int total_mem_mb = base_memory_mb + 1024 + (number_of_sreads_m * SCALE_FACTOR)
  runtime {
    cpu: 1
    memory: "${total_mem_mb}MB"
  }
  output {
    File report = "read_segmentation.report.json"
    File? concatemer_histogram = "concatemer_histogram.png"
    File? ligations_heatmap = "ligations_heatmap.png"
    File? hifi_read_length = "hifi_read_length.png"
    File? sread_length = "sread_length.png"
    File? concatemer_histogram_thumb = "concatemer_histogram_thumb.png"
    File? ligations_heatmap_thumb = "ligations_heatmap_thumb.png"
    File? hifi_read_length_thumb = "hifi_read_length_thumb.png"
    File? sread_length_thumb = "sread_length_thumb.png"
  }
}

task create_kinnex_qc_json {
  input {
    File read_segmentation_report
    File unified_sample_info
    String log_level = "INFO"
  }
  command <<<
    set -e
    python3 <<EOF
import json
import os.path as op
import sys

def create_kinnex_qc_json(read_seg_report_file, unified_info_file):
    """Create KinnEx QC JSON from read segmentation report and unified sample info"""
    try:
        # Read read segmentation report
        with open(read_seg_report_file, 'r') as f:
            read_seg_data = json.load(f)
        
        # Read unified sample info
        with open(unified_info_file, 'r') as f:
            unified_data = json.load(f)
        
        # Extract values from read segmentation report
        values = []
        for attr in read_seg_data.get('attributes', []):
            attr_id = attr.get('id', '')
            value = attr.get('value', '')
            
            if attr_id == 'read_segmentation.reads':
                values.append(str(value))
            elif attr_id == 'read_segmentation.s_reads':
                values.append(str(value))
            elif attr_id == 'read_segmentation.mean_len_s_reads':
                values.append(str(value))
            elif attr_id == 'read_segmentation.percent_full_array':
                values.append(f"{value:.2f}")
            elif attr_id == 'read_segmentation.mean_array_size':
                values.append(f"{value:.2f}")
        
        # Extract uniqLibNo from unified sample info
        uniq_lib_no = None
        for sample_key, sample_data in unified_data.get("data", {}).items():
            if hasattr(sample_data, 'get'):
                uniq_lib_no = sample_data.get('uniqKey')
                if uniq_lib_no:
                    break
        
        if not uniq_lib_no:
            print("Warning: uniqKey not found in unified sample info", file=sys.stderr)
            # Use a default value or generate one
            uniq_lib_no = "default_uniq_key"
        
        # Create the output JSON structure
        output_data = [{
            "dataType": "KN",  # kinnex qc records db
            "uniqLibNo": uniq_lib_no,
            "values": values
        }]
        
        return output_data
        
    except Exception as e:
        print(f"Error creating KinnEx QC JSON: {e}", file=sys.stderr)
        import traceback
        traceback.print_exc(file=sys.stderr)
        return None

# Main execution
read_seg_report_file = "~{read_segmentation_report}"
unified_info_file = "~{unified_sample_info}"

if not op.exists(read_seg_report_file):
    print(f"Error: File {read_seg_report_file} does not exist", file=sys.stderr)
    sys.exit(1)

if not op.exists(unified_info_file):
    print(f"Error: File {unified_info_file} does not exist", file=sys.stderr)
    sys.exit(1)

# Create the KinnEx QC JSON
output_data = create_kinnex_qc_json(read_seg_report_file, unified_info_file)

if output_data:
    # Output as JSON
    json.dump(output_data, open('kinnex_qc.json', 'w'), indent=2, ensure_ascii=False)
    print("Successfully created kinnex_qc.json")
else:
    print("Failed to create KinnEx QC JSON", file=sys.stderr)
    sys.exit(1)
EOF

  >>>
  runtime {
    cpu: 1
    memory: "1GB"
  }
  output {
    File kinnex_qc_json = "kinnex_qc.json"
  }
}

task submit_kinnex_qc_to_lims {
  input {
    File kinnex_qc_json
    String api_key = api_key
    String api_url = api_url
    String log_level = "INFO"
  }
  command <<<
    set -e
    python3 <<EOF
import json
import os.path as op
import sys
import requests

def submit_qc_to_lims(qc_json_file, api_key, api_url):
    """
    Submit KinnEx QC data to LIMS API
    """
    try:
        # Read the QC JSON file
        with open(qc_json_file, 'r') as f:
            qc_data = json.load(f)
        
        # Prepare the API request
        headers = {
            'accept': 'application/json',
            'x-api-key': api_key,
            'Content-Type': 'application/json;charset=UTF-8'
        }
        
        # Make the API call
        print(f"Making API call to {api_url}", file=sys.stderr)
        print(f"Headers: {headers}", file=sys.stderr)
        print(f"Data: {json.dumps(qc_data, indent=2)}", file=sys.stderr)
        
        # Suppress SSL warnings
        import urllib3
        urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)
        
        response = requests.post(api_url, headers=headers, json=qc_data, verify=False, timeout=30)
        
        print(f"Response status code: {response.status_code}", file=sys.stderr)
        print(f"Response headers: {dict(response.headers)}", file=sys.stderr)
        
        if response.status_code == 200:
            try:
                result = response.json()
                print(f"API call successful", file=sys.stderr)
                print(f"Response: {json.dumps(result, indent=2)}", file=sys.stderr)
                return result
            except json.JSONDecodeError as e:
                print(f"JSON decode error: {e}", file=sys.stderr)
                print(f"Response text: {response.text}", file=sys.stderr)
                return None
        else:
            print(f"API call failed with status code: {response.status_code}", file=sys.stderr)
            print(f"Response text: {response.text}", file=sys.stderr)
            return None
            
    except requests.exceptions.RequestException as e:
        print(f"Request exception: {e}", file=sys.stderr)
        return None
    except Exception as e:
        print(f"Unexpected error in API call: {e}", file=sys.stderr)
        import traceback
        traceback.print_exc(file=sys.stderr)
        return None

# Main execution
qc_json_file = "~{kinnex_qc_json}"
api_key = "~{api_key}"
api_url = "~{api_url}"

if not op.exists(qc_json_file):
    print(f"Error: File {qc_json_file} does not exist", file=sys.stderr)
    sys.exit(1)

# Submit QC data to LIMS
api_response = submit_qc_to_lims(qc_json_file, api_key, api_url)

if api_response:
    # Save API response to file
    with open('lims_api_response.json', 'w') as f:
        json.dump(api_response, f, indent=2, ensure_ascii=False)
    print("Successfully submitted QC data to LIMS and saved response")
else:
    print("Failed to submit QC data to LIMS", file=sys.stderr)
    # Create empty response file to indicate failure
    with open('lims_api_response.json', 'w') as f:
        json.dump({"error": "Failed to submit QC data to LIMS"}, f, indent=2)
    sys.exit(1)
EOF
  >>>
  runtime {
    cpu: 1
    memory: "1GB"
  }
  output {
    File lims_api_response = "lims_api_response.json"
  }
}

workflow pb_segment_reads {
  input {
    File eid_ccs
    File? eid_barcode
    File? adapters_fasta
    Int add_memory_mb = 0

    String log_level = "INFO"
    Int nproc = 1
    # ignored
    Int max_nchunks = 1
    File? tmp_dir
    
    # API parameters for LIMS data retrieval
    String api_key = "Initial0)"
    String api_url = "https://api.psomagen.com/api/private/ngsOrd/getInsPlateInfo"
    String qc_api_url = "https://api.psomagen.com/api/private/dataQc/saveDataQc"
  }

  # Parse sample information from CCS XML
  call parse_sample_info {
    input:
      ccs_xml = eid_ccs,
      log_level = log_level
  }

  # Combine sample info with LIMS data from API
  call combine_sample_info {
    input:
      sample_info_json = parse_sample_info.sample_info,
      api_key = api_key,
      api_url = api_url,
      log_level = log_level
  }

  # Create configuration file
  call create_config_file {
    input:
      unified_info_json = combine_sample_info.unified_info,
      log_level = log_level
  }

  call prepare_inputs {
    input:
      ccs_xml = eid_ccs,
      eid_barcode = eid_barcode,
      adapters_fasta = adapters_fasta,
      nproc = 1,
      log_level = log_level
  }

  scatter (chunk_xml in prepare_inputs.chunks) {
    call skera {
      input:
        ccs_xml = chunk_xml,
        adapters_fasta = prepare_inputs.adapters,
        nproc = nproc,
        base_memory_mb = add_memory_mb,
        log_level = log_level
    }
  }

  call gather_sreads {
    input:
      eid_ccs = eid_ccs,
      segmented = skera.segmented,
      base_memory_mb = add_memory_mb,
      log_level = log_level
  }
  Int number_of_sreads = read_int(gather_sreads.num_records_txt)
  Int number_of_sreads_m = number_of_sreads / 1048576

  call pbreports_read_segmentation {
    input:
      segmented = gather_sreads.gathered,
      adapters_fasta = prepare_inputs.adapters,
      skera_report = skera.report,
      read_lengths_csv = skera.read_lengths_csv,
      ligations_csv = skera.ligations_csv,
      number_of_sreads_m = number_of_sreads_m,
      base_memory_mb = add_memory_mb,
      log_level = log_level
  }

  call create_kinnex_qc_json {
    input:
      read_segmentation_report = pbreports_read_segmentation.report,
      unified_sample_info = combine_sample_info.unified_info,
      log_level = log_level
  }

  call submit_kinnex_qc_to_lims {
    input:
      kinnex_qc_json = create_kinnex_qc_json.kinnex_qc_json,
      api_key = api_key,
      api_url = qc_api_url,
      log_level = log_level
  }

  output {
    File segmented_reads = gather_sreads.gathered
    Array[File] segmented_reads_bam = skera.segmented_bam_fn
    Array[File] non_passing_bam = skera.non_passing_bam_fn
    File report_read_segmentation = pbreports_read_segmentation.report
    
    # Additional outputs from LIMS integration
    File sample_info = parse_sample_info.sample_info
    File unified_info = combine_sample_info.unified_info
    File config_file = create_config_file.config_file
    File kinnex_qc_json = create_kinnex_qc_json.kinnex_qc_json
    File lims_api_response = submit_kinnex_qc_to_lims.lims_api_response

    # PNG plot outputs
    File? concatemer_histogram = pbreports_read_segmentation.concatemer_histogram
    File? ligations_heatmap = pbreports_read_segmentation.ligations_heatmap
    File? hifi_read_length = pbreports_read_segmentation.hifi_read_length
    File? sread_length = pbreports_read_segmentation.sread_length
    File? concatemer_histogram_thumb = pbreports_read_segmentation.concatemer_histogram_thumb
    File? ligations_heatmap_thumb = pbreports_read_segmentation.ligations_heatmap_thumb
    File? hifi_read_length_thumb = pbreports_read_segmentation.hifi_read_length_thumb
    File? sread_length_thumb = pbreports_read_segmentation.sread_length_thumb
  }

  meta {
    name: "Read Segmentation with LIMS Integration"
    tags: "ccs isoseq auto-analysis lims"
  }
}
