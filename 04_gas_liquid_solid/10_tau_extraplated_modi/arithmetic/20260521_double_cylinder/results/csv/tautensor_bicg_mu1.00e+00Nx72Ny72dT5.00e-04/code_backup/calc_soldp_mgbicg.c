extern double l2norm(double **);
extern void calc_dp_mgsor(int , pois_fnc *, double ***, double ***, double ***, int , int , int , double , double , int *);
extern void init0(int , int , double **);

extern void mgbicg_01(pois_fnc *, bicg_fnc *, double **, double **);
extern void mgbicg_02(pois_fnc *, bicg_fnc *, double *);
extern void mgbicg_03(pois_fnc *, bicg_fnc *);
extern void mgbicg_04(pois_fnc *, bicg_fnc *, double *);
extern void mgbicg_05(pois_fnc *, bicg_fnc *, double );
extern void mgbicg_06(pois_fnc *, bicg_fnc *, double *);
extern void mgbicg_07(pois_fnc *, bicg_fnc *, double **, double , double );
extern void mgbicg_08(pois_fnc *, bicg_fnc *, double *);
extern void mgbicg_09(pois_fnc *, bicg_fnc *, double , double );





void calc_dp_mgbicg(int level, pois_fnc *pois, bicg_fnc *bicg, 
	double ***dpp, double ***div, double ***res,
	int ite3, int ite2, int ite1, double cr, double emax, int *ans)
{
	int ii, mm;
	double err, err0;
	double cc0, cc1;
	double alp, bet, omg;
	
	
	// mk_rs(para.ny >> 0, para.nx >> 0, &pois[0], dpp[0], div[0], res[0]);
	// err0 = l2norm(res[0]);
	err0 = l2norm(div[0]);
	
	// init0(para.ny, para.nx, dpp[0]);
	calc_dp_mgsor(level, pois, dpp, div, res, 1, ite2, ite1, cr, emax, &ii);
	mgbicg_01(pois, bicg, dpp[0], div[0]);
	init0(para.ny, para.nx, bicg->rt[0]);
	calc_dp_mgsor(level, pois, bicg->rt, bicg->rr, res, 0, ite2, ite1, cr, emax, &ii);
	mgbicg_02(pois, bicg, &cc0);
	
	mm = 1;
	err = 1.0;
	while(err > emax & mm <= ite3){
		mgbicg_03(pois, bicg);
		init0(para.ny, para.nx, bicg->at[0]);
		calc_dp_mgsor(level, pois, bicg->at, bicg->ap, res, 0, ite2, ite1, cr, emax, &ii);
		mgbicg_04(pois, bicg, &alp);
		alp = cc0 / (alp);
		mgbicg_05(pois, bicg, alp);
		mgbicg_06(pois, bicg, &omg);
		mgbicg_07(pois, bicg, dpp[0], alp, omg);
		
		err  = l2norm(bicg->rr[0])/err0;
		if(err < emax) break;
		
		init0(para.ny, para.nx, bicg->rt[0]);
		calc_dp_mgsor(level, pois, bicg->rt, bicg->rr, res, 0, ite2, ite1, cr, emax, &ii);
		mgbicg_08(pois, bicg, &cc1);
		bet = (alp * cc1) / (omg * cc0);
		cc0 = cc1;
		mgbicg_09(pois, bicg, bet, omg);
		mm++;
	}
	// printf("bicg mm = %4d  err = %le\n", mm, err);
	
	*ans = mm;
}

void mgbicg_01(pois_fnc *pois, bicg_fnc *bicg, double **dpp, double **div)
{
	size_t ii, jj;
	size_t ex = para.nx+2;
	size_t ey = para.ny+2;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(ex, ey, pois, bicg, dpp, div)
	#endif
	for(jj=2; jj<ey; jj++){
	for(ii=2; ii<ex; ii++){
		bicg->rr[0][jj][ii] = + div[jj  ][ii  ]
							  - dpp[jj  ][ii-1] * pois[0].xm[jj][ii]
							  - dpp[jj-1][ii  ] * pois[0].ym[jj][ii]
							  - dpp[jj  ][ii  ] * pois[0].cc[jj][ii]
							  - dpp[jj  ][ii+1] * pois[0].xp[jj][ii]
							  - dpp[jj+1][ii  ] * pois[0].yp[jj][ii];
	}
	}
}

void mgbicg_02(pois_fnc *pois, bicg_fnc *bicg, double *sum)
{
	size_t ii, jj;
	size_t ex = para.nx+2;
	size_t ey = para.ny+2;
	double tmp = 0.0;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(ex, ey, pois, bicg) \
	reduction(+:tmp)
	#endif
	for(jj=2; jj<ey; jj++){
	for(ii=2; ii<ex; ii++){
		bicg->r0[jj][ii] = bicg->rt[0][jj][ii];
		bicg->pp[jj][ii] = bicg->rt[0][jj][ii];
		
		tmp += bicg->r0[jj][ii] * bicg->rt[0][jj][ii];
	}
	}
	
	*sum = tmp;
}

void mgbicg_03(pois_fnc *pois, bicg_fnc *bicg)
{
	size_t ii, jj;
	size_t ex = para.nx+2;
	size_t ey = para.ny+2;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(ex, ey, pois, bicg)
	#endif
	for(jj=2; jj<ey; jj++){
	for(ii=2; ii<ex; ii++){
		bicg->ap[0][jj][ii] = + bicg->pp[jj  ][ii-1] * pois[0].xm[jj][ii]
							  + bicg->pp[jj-1][ii  ] * pois[0].ym[jj][ii]
							  + bicg->pp[jj  ][ii  ] * pois[0].cc[jj][ii]
							  + bicg->pp[jj  ][ii+1] * pois[0].xp[jj][ii]
							  + bicg->pp[jj+1][ii  ] * pois[0].yp[jj][ii];
	}
	}
}

void mgbicg_04(pois_fnc *pois, bicg_fnc *bicg, double *sum)
{
	size_t ii, jj;
	size_t ex = para.nx+2;
	size_t ey = para.ny+2;
	double tmp = 0.0;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(ex, ey, pois, bicg) \
	reduction(+:tmp)
	#endif
	for(jj=2; jj<ey; jj++){
	for(ii=2; ii<ex; ii++){
		tmp += bicg->r0[jj][ii] * bicg->at[0][jj][ii];
	}
	}
	
	*sum = tmp;
}

void mgbicg_05(pois_fnc *pois, bicg_fnc *bicg, double alp)
{
	size_t ii, jj;
	size_t ex = para.nx+2;
	size_t ey = para.ny+2;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(ex, ey, pois, bicg, alp)
	#endif
	for(jj=2; jj<ey; jj++){
	for(ii=2; ii<ex; ii++){
		bicg->ee[jj][ii] = bicg->rr[0][jj][ii] - alp * bicg->ap[0][jj][ii];
		bicg->et[jj][ii] = bicg->rt[0][jj][ii] - alp * bicg->at[0][jj][ii];
	}
	}
}

void mgbicg_06(pois_fnc *pois, bicg_fnc *bicg, double *sum)
{
	size_t ii, jj;
	size_t ex = para.nx+2;
	size_t ey = para.ny+2;
	double tmp1 = 0.0, tmp2 = 0.0;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(ex, ey, pois, bicg) \
	reduction(+:tmp1, tmp2)
	#endif
	for(jj=2; jj<ey; jj++){
	for(ii=2; ii<ex; ii++){
		bicg->ae[jj][ii] = + bicg->et[jj  ][ii-1] * pois[0].xm[jj][ii]
						   + bicg->et[jj-1][ii  ] * pois[0].ym[jj][ii]
						   + bicg->et[jj  ][ii  ] * pois[0].cc[jj][ii]
						   + bicg->et[jj  ][ii+1] * pois[0].xp[jj][ii]
						   + bicg->et[jj+1][ii  ] * pois[0].yp[jj][ii];
		tmp1 += bicg->ae[jj][ii] * bicg->ee[jj][ii];
		tmp2 += bicg->ae[jj][ii] * bicg->ae[jj][ii];
	}
	}
	
	*sum = tmp1 / (tmp2+1.0e-99);
}

void mgbicg_07(pois_fnc *pois, bicg_fnc *bicg, double **dpp, double alp, double omg)
{
	size_t ii, jj;
	size_t ex = para.nx+2;
	size_t ey = para.ny+2;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(ex, ey, pois, bicg, dpp, alp, omg)
	#endif
	for(jj=2; jj<ey; jj++){
	for(ii=2; ii<ex; ii++){
		dpp[jj][ii]         += + alp * bicg->pp[jj][ii]
							   + omg * bicg->et[jj][ii];
		bicg->rr[0][jj][ii]  =         bicg->ee[jj][ii]
							   - omg * bicg->ae[jj][ii];
	}
	}
}

void mgbicg_08(pois_fnc *pois, bicg_fnc *bicg, double *sum)
{
	size_t ii, jj;
	size_t ex = para.nx+2;
	size_t ey = para.ny+2;
	double tmp = 0.0;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(ex, ey, pois, bicg) \
	reduction(+:tmp)
	#endif
	for(jj=2; jj<ey; jj++){
	for(ii=2; ii<ex; ii++){
		tmp += bicg->r0[jj][ii] * bicg->rt[0][jj][ii];
	}
	}
	
	*sum = tmp;
}

void mgbicg_09(pois_fnc *pois, bicg_fnc *bicg, double bet, double omg)
{
	size_t ii, jj;
	size_t ex = para.nx+2;
	size_t ey = para.ny+2;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(ex, ey, pois, bicg, bet, omg)
	#endif
	for(jj=2; jj<ey; jj++){
	for(ii=2; ii<ex; ii++){
		bicg->pp[jj][ii] = +          bicg->rt[0][jj][ii]
						   + bet * (+ bicg->pp   [jj][ii]
								    - bicg->at[0][jj][ii] * omg);
	}
	}
}

