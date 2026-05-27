void initial_uu(coord **uu)
{
	int ii, jj;
	int para_ny_4 = para.ny+4;
	int para_nx_4 = para.nx+4;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(para_nx_4, para_ny_4, uu)
	#endif
	for(jj=0; jj<para_ny_4; jj++)
	for(ii=0; ii<para_nx_4; ii++){
		uu[jj][ii].xx = 0.0;
	}
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(para_nx_4, para_ny_4, uu)
	#endif
	for(jj=0; jj<para_ny_4; jj++)
	for(ii=0; ii<para_nx_4; ii++){
		uu[jj][ii].yy = 0.0;
	}
	
	
}