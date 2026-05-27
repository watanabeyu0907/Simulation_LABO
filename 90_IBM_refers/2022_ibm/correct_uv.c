void correct_uv(coord **uu, coord **vx)
{
	int ii, jj;
	int para_nx_1 = para.nx+1;
	int para_nx_2 = para.nx+2;
	int para_ny_1 = para.ny+1;
	int para_ny_2 = para.ny+2;
	
	
	// collect uu
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(para_nx_1, para_ny_2, uu, vx)
	#endif
	for(jj=2; jj<para_ny_2; jj++)
	for(ii=2; ii<para_nx_1; ii++){

		uu[jj][ii].xx += vx[jj][ii].xx;
		
	}
	
	// collect vv
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(para_nx_2, para_ny_1, uu, vx)
	#endif
	for(jj=2; jj<para_ny_1; jj++)
	for(ii=2; ii<para_nx_2; ii++){

		uu[jj][ii].yy += vx[jj][ii].yy;
		
	}
	
}

