#!/bin/bash
#PJM -N omp
#PJM -j
#PJM --interact
#PJM -g go20
#PJM -L rscgrp=interactive-o
#PJM -L node=1
#PJM -L elapse=1:00:00
#PJM --omp thread=48

./a.out
