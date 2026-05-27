void bicg_00(pois_fnc **pois)
{
	int ii, jj;
	int para_ny_2 = para.ny+2;
	int para_nx_2 = para.nx+2;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for  \
	default(none) \
	private(ii, jj) \
	shared(para, para_nx_2, para_ny_2, pois)
	#endif
	for(jj=2; jj<para_ny_2; jj++)
	for(ii=2; ii<para_nx_2; ii++){

		pois[jj][ii].xm = para.idx*para.idx;
		pois[jj][ii].xp = para.idx*para.idx;
		pois[jj][ii].ym = para.idy*para.idy;
		pois[jj][ii].yp = para.idy*para.idy;
		
		pois[jj][ii].cc =+pois[jj][ii].xm
						 +pois[jj][ii].xp
						 +pois[jj][ii].ym
						 +pois[jj][ii].yp;
						
		
		if(ii == 2){
			pois[jj][ii].cc = pois[jj][ii].cc - pois[jj][ii].xm;
			pois[jj][ii].xm = 0.0;
		}
		if(ii == para.nx+1){			
			pois[jj][ii].cc = pois[jj][ii].cc - pois[jj][ii].xp;
			pois[jj][ii].xp = 0.0;
		}
		if(jj == 2){
			pois[jj][ii].cc = pois[jj][ii].cc - pois[jj][ii].ym;
			pois[jj][ii].ym = 0.0;
		}
		if(jj == para.ny+1){
			pois[jj][ii].cc = pois[jj][ii].cc - pois[jj][ii].yp;
			pois[jj][ii].yp = 0.0;
		}
		
		pois[jj][ii].ic = 1.0/(pois[jj][ii].cc+1.0e-99);
		
	}

}

void bicg_01(pois_fnc **pois, double ** dp, double **div, double *sum)
{
	int ii, jj;
	int para_ny_2 = para.ny+2;
	int para_nx_2 = para.nx+2;
	double lap_d, lap_p;
	double sum0=0.0, sum1=0.0, sum2=0.0, sum3=0.0, sum4=0.0, sum5=0.0;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for  \
	default(none) \
	private(ii, jj, lap_d, lap_p) \
	shared(para_nx_2, para_ny_2, pois, div, dp) \
	reduction(+:sum0, sum1, sum2, sum3, sum4, sum5)
	#endif
	for(jj=2; jj<para_ny_2; jj++)
	for(ii=2; ii<para_nx_2; ii++){
		
		lap_d = +div[jj  ][ii-1]*pois[jj][ii].xm
				+div[jj-1][ii  ]*pois[jj][ii].ym
				-div[jj  ][ii  ]*pois[jj][ii].cc
				+div[jj  ][ii+1]*pois[jj][ii].xp
				+div[jj+1][ii  ]*pois[jj][ii].yp;
				
		lap_p = +dp[jj  ][ii-1]*pois[jj][ii].xm
				+dp[jj-1][ii  ]*pois[jj][ii].ym
				-dp[jj  ][ii  ]*pois[jj][ii].cc
				+dp[jj  ][ii+1]*pois[jj][ii].xp
				+dp[jj+1][ii  ]*pois[jj][ii].yp;
		
		sum0 += lap_d*lap_d;
		sum1 += lap_p*lap_p;
		sum2 += div[jj][ii]*div[jj][ii];
		sum3 += lap_d*lap_p;
		sum4 += lap_d*div[jj][ii];
		sum5 += lap_p*div[jj][ii];
	
	}
	
	sum[0] = sum0;
	sum[1] = sum1;
	sum[2] = sum2;
	sum[3] = sum3;
	sum[4] = sum4;
	sum[5] = sum5;
	
}

void bicg_02(double **dpp, double **div, double cf1, double cf2)
{
	int ii, jj;
	int para_ny_2 = para.ny+2;
	int para_nx_2 = para.nx+2;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for  \
	default(none) \
	private(ii, jj) \
	shared(para_nx_2, para_ny_2, cf1, cf2, div, dpp)
	#endif
	for(jj=2; jj<para_ny_2; jj++)
	for(ii=2; ii<para_nx_2; ii++){
		
		dpp[jj][ii] = + cf1*div[jj][ii]
					  + cf2*dpp[jj][ii];
					 

	}
	
}

void bicg_03(pois_fnc **pois, bicg_fnc **bicg, double **dpp, double **div, double *sum)
{
	int ii, jj;
	int para_ny_2 = para.ny+2;
	int para_nx_2 = para.nx+2;
	double ddp;
	double tmp = 0.0;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for  \
	default(none) \
	private(ii, jj, ddp) \
	shared(para_nx_2, para_ny_2, div, dpp, pois, bicg) \
	reduction(+:tmp)
	#endif
	for(jj=2; jj<para_ny_2; jj++)
	for(ii=2; ii<para_nx_2; ii++){
	
		ddp = +dpp[jj  ][ii-1]*pois[jj][ii].xm
			  +dpp[jj-1][ii  ]*pois[jj][ii].ym
			  -dpp[jj  ][ii  ]*pois[jj][ii].cc
			  +dpp[jj  ][ii+1]*pois[jj][ii].xp
			  +dpp[jj+1][ii  ]*pois[jj][ii].yp
			  -div[jj  ][ii  ];
		
		bicg[jj][ii].r0 = ddp*pois[jj][ii].ic;
		bicg[jj][ii].pp = bicg[jj][ii].r0;
		bicg[jj][ii].rr = bicg[jj][ii].r0;
		
		tmp += bicg[jj][ii].r0*bicg[jj][ii].r0;
		
	}
	
	*sum = tmp;
	
}

void bicg_04(pois_fnc **pois, bicg_fnc **bicg, double *sum)
{
	int ii, jj;
	int para_ny_2 = para.ny+2;
	int para_nx_2 = para.nx+2;
	double tmp = 0.0;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for  \
	default(none) \
	private(ii, jj) \
	shared(para_nx_2, para_ny_2, pois, bicg) \
	reduction(+:tmp)
	#endif
	for(jj=2; jj<para_ny_2; jj++)
	for(ii=2; ii<para_nx_2; ii++){
	
		bicg[jj][ii].ap =(-bicg[jj  ][ii-1].pp*pois[jj][ii].xm
						  -bicg[jj-1][ii  ].pp*pois[jj][ii].ym
						  +bicg[jj  ][ii  ].pp*pois[jj][ii].cc
						  -bicg[jj  ][ii+1].pp*pois[jj][ii].xp
						  -bicg[jj+1][ii  ].pp*pois[jj][ii].yp)
						  *pois[jj  ][ii  ].ic;
		
		tmp += bicg[jj][ii].r0*bicg[jj][ii].ap;
		
	}
	
	*sum = tmp;
	
}

void bicg_05(bicg_fnc **bicg, double aa)
{
	int ii, jj;
	int para_ny_2 = para.ny+2;
	int para_nx_2 = para.nx+2;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for  \
	default(none) \
	private(ii, jj) \
	shared(para_nx_2, para_ny_2, aa, bicg)
	#endif
	for(jj=2; jj<para_ny_2; jj++)
	for(ii=2; ii<para_nx_2; ii++){
	
		bicg[jj][ii].ee = +bicg[jj][ii].rr
						  -bicg[jj][ii].ap*aa;
		
	}
	
}

void bicg_06(pois_fnc **pois, bicg_fnc **bicg, double *sum)
{
	int ii, jj;
	int para_ny_2 = para.ny+2;
	int para_nx_2 = para.nx+2;
	double sum0=0.0, sum1=0.0;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for  \
	default(none) \
	private(ii, jj) \
	shared (para_nx_2, para_ny_2, pois, bicg) \
	reduction(+:sum0, sum1)
	#endif
	for(jj=2; jj<para_ny_2; jj++)
	for(ii=2; ii<para_nx_2; ii++){
		
		bicg[jj][ii].ae =(-bicg[jj  ][ii-1].ee*pois[jj][ii].xm
						  -bicg[jj-1][ii  ].ee*pois[jj][ii].ym
						  +bicg[jj  ][ii  ].ee*pois[jj][ii].cc
						  -bicg[jj  ][ii+1].ee*pois[jj][ii].xp
						  -bicg[jj+1][ii  ].ee*pois[jj][ii].yp)
						  *pois[jj  ][ii  ].ic;
		
		sum0 += bicg[jj][ii].ae*bicg[jj][ii].ee;
		sum1 += bicg[jj][ii].ae*bicg[jj][ii].ae;
		
	}
	
	sum[0] = sum0;
	sum[1] = sum1;
	
}

void bicg_07(bicg_fnc **bicg, double **dpp, double aa, double c3, double *sum)
{
	int ii, jj;
	int para_ny_2 = para.ny+2;
	int para_nx_2 = para.nx+2;
	double tmp = 0.0;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for  \
	default(none) \
	private(ii, jj) \
	shared (para_nx_2, para_ny_2, aa, c3, dpp, bicg) \
	reduction(+:tmp)
	#endif
	for(jj=2; jj<para_ny_2; jj++)
	for(ii=2; ii<para_nx_2; ii++){
		
		dpp[jj][ii] += +c3*bicg[jj][ii].ee
					   +aa*bicg[jj][ii].pp;
		
		bicg[jj][ii].rr =     bicg[jj][ii].ee
						 - c3*bicg[jj][ii].ae;
		
		tmp += bicg[jj][ii].r0*bicg[jj][ii].rr;
		
	}
	
	*sum = tmp;	
	
}

void bicg_08(pois_fnc **pois, double **dpp, double **div, double *sum)
{
	int ii, jj;
	int para_ny_2 = para.ny+2;
	int para_nx_2 = para.nx+2;
	double ddp;
	double tmp = 0.0;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for  \
	default(none) \
	private(ii, jj, ddp) \
	shared (para_nx_2, para_ny_2, dpp, pois, div) \
	reduction(+:tmp)
	#endif
	for(jj=2; jj<para_ny_2; jj++)
	for(ii=2; ii<para_nx_2; ii++){
		
		ddp = +dpp[jj  ][ii-1]*pois[jj][ii].xm
			  +dpp[jj-1][ii  ]*pois[jj][ii].ym
			  -dpp[jj  ][ii  ]*pois[jj][ii].cc
			  +dpp[jj  ][ii+1]*pois[jj][ii].xp
			  +dpp[jj+1][ii  ]*pois[jj][ii].yp
			  -div[jj][ii];
		
		tmp += ddp*ddp;
	
	}
	
	*sum = sqrt(tmp/(double)(para.nx*para.ny));;	
	
}

void bicg_09(bicg_fnc **bicg, double bb, double c3)
{
	int ii, jj;
	int para_ny_2 = para.ny+2;
	int para_nx_2 = para.nx+2;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for  \
	default(none) \
	private(ii, jj) \
	shared(para_nx_2, para_ny_2, bb, c3, bicg)
	#endif
	for(jj=2; jj<para_ny_2; jj++)
	for(ii=2; ii<para_nx_2; ii++){
		
		bicg[jj][ii].pp = +bicg[jj][ii].rr
						  +bb*(bicg[jj][ii].pp - c3*bicg[jj][ii].ap);
		
	}
	
	
}


