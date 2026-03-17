# !/bin/bash

docker build -t semi_auto_bi_module .

docker save -o semi_auto_bi_module.tar semi_auto_bi_module