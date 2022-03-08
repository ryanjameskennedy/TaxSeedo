#!/bin/bash

wget -r -np -nH --cut-dirs 2 --reject "index.html*" https://share.scelse.ntu.edu.sg/files/TaxSeedoDB/data
pip install .