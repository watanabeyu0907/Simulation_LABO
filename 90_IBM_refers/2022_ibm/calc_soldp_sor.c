void calc_soldp_sor(double **dp, double **div, int rem, double *sum)
{
	int ii, jj;
	int para_ny_2 = para.ny+2;
	int para_nx_2 = para.nx+2;
	int sx_rem_2;
	int sy_rem_2;
	int sx[8] = {0, 1, 1, 0};
	int sy[8] = {0, 1, 0, 1};
	
	sx_rem_2 = sx[rem]+2;
	sy_rem_2 = sy[rem]+2;
	
	double tmp1, tmp2;
	double epsi;
	double tmp = 0.0;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for simd\
	default(none) \
	private(ii, epsi, tmp1, tmp2) \
	shared(para, para_nx_2, para_ny_2, sy_rem_2, sx_rem_2, dp, div) \
	reduction(+:tmp)
	#endif
	for(jj=sy_rem_2; jj<para_ny_2; jj+=2){
	for(ii=sx_rem_2; ii<para_nx_2; ii+=2){
		
		epsi = dp[jj][ii];
		tmp1 =  +(+dp[jj  ][ii-1]
				  +dp[jj  ][ii+1])*para.idx*para.idx
				+(+dp[jj-1][ii  ]
				  +dp[jj+1][ii  ])*para.idy*para.idy;
		
		tmp2 = (-1.0*div[jj][ii]+tmp1)
				/(2.0*(
					+1.0*para.idx*para.idx
					+1.0*para.idy*para.idy
				));
				
		dp[jj][ii] += para.Cr*(tmp2-dp[jj][ii]);
			
		epsi = 1.0 - dp[jj][ii]/epsi;		
		
		tmp+=epsi*epsi;
	}
	}
	
	*sum = tmp;
	
}


