void correct_up(coord **uu, double **pp, double **dp)
{
	int ii, jj;
	int para_nx_1 = para.nx+1;
	int para_nx_2 = para.nx+2;
	int para_ny_1 = para.ny+1;
	int para_ny_2 = para.ny+2;
	double lap;
		
	
	// collect uu
	#ifdef _OPENMP
	#pragma omp parallel for  \
	default(none) \
	private(ii, jj) \
	shared(para, para_nx_1, para_ny_2, uu, dp)
	#endif
	for(jj=2; jj<para_ny_2; jj++)
	for(ii=2; ii<para_nx_1; ii++){

		uu[jj][ii].xx -= (-dp[jj  ][ii  ]
						  +dp[jj  ][ii+1])
						*para.idx*para.dT;
	}
	
	// collect vv
	#ifdef _OPENMP
	#pragma omp parallel for  \
	default(none) \
	private(ii, jj) \
	shared(para, para_nx_2, para_ny_1, uu, dp)
	#endif
	for(jj=2; jj<para_ny_1; jj++)
	for(ii=2; ii<para_nx_2; ii++){

		uu[jj][ii].yy -= (-dp[jj  ][ii  ]
						  +dp[jj+1][ii  ])
						*para.idy*para.dT;
	}

	// correct pressure
	#pragma omp parallel for  \
	default(none) \
	private(ii, jj, lap) \
	shared(para, para_nx_2, para_ny_2, pp, dp)
	for(jj=2; jj<para_ny_2; jj++)
	for(ii=2; ii<para_nx_2; ii++){

		lap = +(+1.0*dp[jj  ][ii-1]
				-2.0*dp[jj  ][ii  ]
				+1.0*dp[jj  ][ii+1])*para.idx*para.idx
			  +(+1.0*dp[jj-1][ii  ]
				-2.0*dp[jj  ][ii  ]
				+1.0*dp[jj+1][ii  ])*para.idy*para.idy;
		lap *= (para.mu/para.ro);
				
		pp[jj][ii] += dp[jj][ii] -0.5*lap*para.dT;
		// pp[jj][ii] += dp[jj][ii];
	}
	
}

