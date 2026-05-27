void monitr_aaa(int tt, double **data, double **aaa, coord **aax)
{
	int ii, jj;
	
	double sum = 0.0;
	double smx = 0.0;
	double smy = 0.0;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for\
	private(ii) \
	reduction(+: sum, smx, smy)
	#endif
	for(jj=2; jj<para.ny+2; jj++){
	for(ii=2; ii<para.nx+2; ii++){
		sum += aaa[jj][ii];
		smx +=	+0.5*aax[jj  ][ii-1].xx
				+0.5*aax[jj  ][ii  ].xx;
		smy +=	+0.5*aax[jj-1][ii  ].yy
				+0.5*aax[jj  ][ii  ].yy;
	}
	}
	sum /= (double)(para.nx*para.ny);
	smx /= (double)(para.nx*para.ny);
	smy /= (double)(para.nx*para.ny);
	
	data[tt][ 6] = sum;
	data[tt][ 7] = smx;
	data[tt][ 8] = smy;
	data[tt][ 9] = sum/para.Da;
	data[tt][10] = smx/para.Da;
	data[tt][11] = smy/para.Da;
}

