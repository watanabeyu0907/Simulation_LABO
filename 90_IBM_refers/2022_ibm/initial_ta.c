void initial_ta(double ***aa, coord ***ax)
{
	int ii, jj, kk;
	int para_ny_4 = para.ny+4;
	int para_nx_4 = para.nx+4;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for  simd \
	default(none) \
	private(ii, jj, kk) \
	shared(para, para_nx_4, para_ny_4, ax)
	#endif
	for(kk=0; kk<para.np; kk++)
	for(jj=0; jj<para_ny_4; jj++){
	for(ii=0; ii<para_nx_4; ii++){
		ax[kk][jj][ii].xx = 0.0;
		ax[kk][jj][ii].yy = 0.0;
	}
	}
	
	#ifdef _OPENMP
	#pragma omp parallel for  simd \
	default(none) \
	private(ii, jj, kk) \
	shared(para, para_nx_4, para_ny_4, aa)
	#endif
	for(kk=0; kk<para.np; kk++)
	for(jj=0; jj<para_ny_4; jj++){
	for(ii=0; ii<para_nx_4; ii++){
		aa[kk][jj][ii]    = 0.0;
	}
	}
	
}

