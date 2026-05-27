void boundary_uu(coord **uu)
{
	int ii, jj;
	int para_ny_2 = para.ny+2;
	int para_nx_2 = para.nx+2;


	// B.C. @ x direction
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(jj) \
	shared(para,para_ny_2,uu)
	#endif
	for(jj=2; jj<para_ny_2; jj++){
		uu[jj][        0].xx = -uu[jj][        2].xx;
		uu[jj][        1].xx =  0.0;
		uu[jj][para.nx+1].xx =  0.0;
		uu[jj][para.nx+2].xx = -uu[jj][para.nx  ].xx;
		uu[jj][para.nx+3].xx = -uu[jj][para.nx-1].xx;
	}
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(jj) \
	shared(para,para_ny_2,uu)
	#endif
	for(jj=1; jj<para_ny_2; jj++){
		uu[jj][        0].yy = -uu[jj][        3].yy;
		uu[jj][        1].yy = -uu[jj][        2].yy;
		uu[jj][para.nx+2].yy = -uu[jj][para.nx+1].yy;
		uu[jj][para.nx+3].yy = -uu[jj][para.nx  ].yy;
	}
	
	// B.B. @ y direction
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii) \
	shared(para,para_nx_2,uu)
	#endif	
	for(ii=1; ii<para_nx_2; ii++){
		uu[        0][ii].xx = -uu[        3][ii].xx;
		uu[        1][ii].xx = -uu[        2][ii].xx;
		uu[para.ny+2][ii].xx = 2.0*para.wu
							   -uu[para.ny+1][ii].xx;
		uu[para.ny+3][ii].xx = 2.0*para.wu
							   -uu[para.ny  ][ii].xx;
	}
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii) \
	shared(para,para_nx_2,uu)
	#endif
	for(ii=2; ii<para_nx_2; ii++){
		uu[        0][ii].yy = -uu[        2][ii].yy;
		uu[        1][ii].yy = 0.0;
		uu[para.ny+1][ii].yy = 0.0;
		uu[para.ny+2][ii].yy = -uu[para.ny  ][ii].yy;
		uu[para.ny+3][ii].yy = -uu[para.ny-1][ii].yy;
	}	

}

