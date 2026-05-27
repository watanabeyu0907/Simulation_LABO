void initial_aa(double **aa, coord **ax)
{
	int ii, jj;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	private(ii)
	#endif
	for(jj=0; jj<para.ny+4; jj++){
	for(ii=0; ii<para.nx+4; ii++){
		
		aa[jj][ii]    = 0.0;
		ax[jj][ii].xx = 0.0;
		ax[jj][ii].yy = 0.0;
		
	}
	}
	
}

