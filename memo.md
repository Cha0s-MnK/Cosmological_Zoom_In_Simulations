```bash
cd /home/czkong/_ic/CosmosZoomIn
mcluster -B 0 -C 3 -f2 -m 0.08 -a -1.3 -m 0.5 -a -2.3 -m 60.0 -N 10660 -o N10kR028 -P 0 -R 0.28 -t 0 -u 1
mcluster -B 0 -C 3 -f2 -m 0.08 -a -1.3 -m 0.5 -a -2.3 -m 60.0 -N 10660 -o N10kR028 -P 1 -R 0.28 -t 0 -u 1 -W 5.0

mkdir build
python prepare-config.py config/config_test.sh ./build
make CONFIG=config/config_test.sh build
my/run.sh 32 _ic/CosmosZoomIn/N10kR028Cosmos _param_test.txt N10kR028Cosmos
my/run.sh 32 _ic/CosmosZoomIn/N10kR028Cosmos _param_test.txt N10kR028Cosmos2

mkdir build
python prepare-config.py config/config_cosmos.sh ./build
make CONFIG=config/config_cosmos.sh build
my/run.sh 2048 _ic/CosmosZoomIn/snapdir_000 _param_cosmos.txt CosmosZoomIn -j
my/run.sh 128 _ic/CosmosZoomIn/snapdir_000 _param_cosmos.txt TestCosmosZoomIn
```