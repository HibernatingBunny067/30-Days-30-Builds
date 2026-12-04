#!/usr/bin/env bash

set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
RUN="blockMesh > log.blockMesh \
  && decomposePar -force > log.decomposePar \
  && mpirun -np 4 buoyantPimpleFoam -parallel 2>&1 | tee log.buoyantPimpleFoam \
  && reconstructPar > log.reconstructPar"
CMD="${*:-$RUN}"
docker run --rm --user "$(id -u):$(id -g)" -v "$HERE/case":/case \
    opencfd/openfoam-run:2506 -c "cd /case && $CMD"
