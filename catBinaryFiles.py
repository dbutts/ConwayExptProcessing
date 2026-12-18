import os 
from pathlib import Path

def catBinaryFiles():
    filesToCat = input("Plexon files to concatenate (separate by commas): ").split(',')
    outdir = input("Output directory: ")
    Path(outdir).mkdir(parents=True, exist_ok=True)
    filesToCat = [f.strip() for f in filesToCat]


    expt_date = Path(filesToCat[0]).stem.split('_')[0]
    subject = Path(filesToCat[0]).stem.split('_')[2]
    outfile_fn = os.path.join(
    outdir,
    f"{expt_date}_{'_'.join(Path(p).stem.split('_')[1] for p in filesToCat)}_{subject}.dat"
)

    with open(outfile_fn, 'wb') as outfile:
        for fn in filesToCat:
            with open(fn, 'rb') as infile:
                while True:
                    chunk = infile.read(1024 * 1024)
                    if not chunk:
                        break
                    outfile.write(chunk)

if __name__ == "__main__":
    catBinaryFiles()