#!/usr/bin/env python3
"""
Parallel NCBI protein downloader with partitioned download space
"""

from Bio import Entrez
from dotenv import load_dotenv
import os
import json
from tqdm import tqdm
from concurrent.futures import ThreadPoolExecutor, as_completed
import threading
import time

load_dotenv()
Entrez.email = "lexuankyxd@gmail.com"
Entrez.api_key = os.getenv("NCBI_API")
# Configuration
BATCH_SIZE = 1000
NUM_WORKERS = 10  # Number of parallel download threads
OUTPUT_FILE = "phospholipase.gp"
PROGRESS_FILE = "progress.json"
TERM = "phospholipase"
LOCK = threading.Lock()

def load_progress():
    """Load download progress from file"""
    try:
        with open(PROGRESS_FILE, 'r') as f:
            return json.load(f)
    except:
        return {"completed_ranges": [], "total": 0}

def save_progress(progress):
    """Save download progress to file"""
    with LOCK:
        with open(PROGRESS_FILE, 'w') as f:
            json.dump(progress, f)

def get_total_count():
    """Get total number of phospholipase proteins"""
    handle = Entrez.esearch(db="protein", term=TERM, retmax=1)
    record = Entrez.read(handle)
    handle.close()
    return int(record["Count"])

def download_partition(start, end, progress_dict, pbar):
    """Download a specific partition of the data"""
    retstart = start
    partition_id = f"{start}-{end}"

    while retstart < end:
        try:
            current_batch = min(BATCH_SIZE, end - retstart)

            # Search for IDs
            handle = Entrez.esearch(
                db="protein",
                term=TERM,
                retmax=current_batch,
                retstart=retstart
            )
            record = Entrez.read(handle)
            handle.close()

            ids = record["IdList"]
            if not ids:
                break

            # Fetch sequences
            handle = Entrez.efetch(
                db="protein",
                id=ids,
                rettype="gp",
                retmode="text"
            )
            sequences = handle.read()
            handle.close()

            # Write to file (thread-safe)
            with LOCK:
                with open(OUTPUT_FILE, "a") as f:
                    f.write(sequences)

            # Update progress
            retstart += current_batch
            pbar.update(current_batch)

            # Save progress
            progress_dict["completed_ranges"].append((start, retstart))
            save_progress(progress_dict)

            # Small delay to avoid overwhelming NCBI (even with API key)
            time.sleep(0.1)

        except KeyboardInterrupt:
            return False
        except Exception as e:
            # Retry on error after a short delay
            time.sleep(1)
            continue

    return True

def create_partitions(total, num_workers, completed_ranges):
    """Create download partitions avoiding already completed ranges"""
    partition_size = total // num_workers
    partitions = []

    for i in range(num_workers):
        start = i * partition_size
        end = (i + 1) * partition_size if i < num_workers - 1 else total

        # Skip if this range is already completed
        already_done = False
        for comp_start, comp_end in completed_ranges:
            if comp_start <= start and comp_end >= end:
                already_done = True
                break

        if not already_done:
            partitions.append((start, end))

    return partitions

def main():
    print("Fetching total count...")
    total = get_total_count()
    print(f"Total {TERM} proteins: {total}")

    # Load previous progress
    progress = load_progress()
    progress["total"] = total

    # Create partitions
    partitions = create_partitions(total, NUM_WORKERS, progress.get("completed_ranges", []))

    if not partitions:
        print("All partitions already downloaded!")
        return

    print(f"Starting download with {NUM_WORKERS} workers")
    print(f"Partitions: {partitions}")

    # Create progress bar
    completed = sum(end - start for start, end in progress.get("completed_ranges", []))
    pbar = tqdm(total=total, initial=completed, desc="Downloading")

    # Download in parallel
    try:
        with ThreadPoolExecutor(max_workers=NUM_WORKERS) as executor:
            futures = []
            for start, end in partitions:
                future = executor.submit(download_partition, start, end, progress, pbar)
                futures.append(future)

            # Wait for all downloads to complete
            for future in as_completed(futures):
                try:
                    success = future.result()
                    if not success:
                        print("\nDownload interrupted")
                        break
                except Exception as e:
                    print(f"\nError in worker: {e}")

    except KeyboardInterrupt:
        print("\nDownload interrupted by user")

    finally:
        pbar.close()
        print(f"\nDownloaded protein sequences to {OUTPUT_FILE}")
        print(f"Progress saved to {PROGRESS_FILE}")

if __name__ == "__main__":
    main()
