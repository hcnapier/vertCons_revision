 #!/bin/bash
#SBATCH --job-name=getTanData
#SBATCH --time=00:30:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1

cd /work/hcn4/260630_vertCons_wd/scTrx/rObjs/

wget -O guineaPig.rds https://api.figshare.com/v2/file/download/64577391
wget -O pig.rds https://api.figshare.com/v2/file/download/64577394
wget -O rabbit.rds https://api.figshare.com/v2/file/download/64577397
wget -O mouse.rds https://api.figshare.com/v2/file/download/65232021
wget -O rat.rds https://api.figshare.com/v2/file/download/65232027
wget -O macaque.rds https://api.figshare.com/v2/file/download/65242284
# human all (not preeclamptic)
wget -O human_list.rds https://api.figshare.com/v2/file/download/65242284
# human all, including preeclamptic
#wget -O human.rds https://api.figshare.com/v2/file/download/68172652
wget -O goat.rds https://api.figshare.com/v2/file/download/64577388
wget -O dog.rds https://api.figshare.com/v2/file/download/64577382
wget -O cow.rds https://api.figshare.com/v2/file/download/64577376