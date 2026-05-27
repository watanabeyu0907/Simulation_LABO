void boundary_pp(double **pp)
{
	int ii, jj;
	int para_ny_2 = para.ny+2;
	int para_nx_2 = para.nx+2;


	// B.C. @ x direction
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii) \
	shared(para,para_ny_2,pp)
	#endif
	for(jj=2; jj<para_ny_2; jj++){
		pp[jj][        0] = pp[jj][        3];
		pp[jj][        1] = pp[jj][        2];
		pp[jj][para.nx+2] = pp[jj][para.nx+1];
		pp[jj][para.nx+3] = pp[jj][para.nx  ];
	}
	
	// B.B. @ y direction
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii) \
	shared(para,para_nx_2,pp)
	#endif
	for(ii=2; ii<para_nx_2; ii++){
		pp[        0][ii] = pp[        3][ii];
		pp[        1][ii] = pp[        2][ii];
		pp[para.ny+2][ii] = pp[para.ny+1][ii];
		pp[para.ny+3][ii] = pp[para.ny  ][ii];		
	}

}

