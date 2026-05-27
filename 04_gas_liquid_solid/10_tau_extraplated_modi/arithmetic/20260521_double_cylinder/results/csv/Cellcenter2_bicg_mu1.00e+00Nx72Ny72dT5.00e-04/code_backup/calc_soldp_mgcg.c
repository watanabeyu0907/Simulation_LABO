extern double l2norm(double **);
extern void calc_dp_mgsor(int , pois_fnc *, double ***, double ***, double ***, int , int , int , double , double , int *);
extern void init0(int , int , double **);
extern void cg_01(pois_fnc *, bicg_fnc *, double **, double **);
extern void cg_02(pois_fnc *, bicg_fnc *, double *);
extern void cg_03(pois_fnc *, bicg_fnc *);
extern void cg_04(pois_fnc *, bicg_fnc *, double *);
extern void cg_05(pois_fnc *, bicg_fnc *, double **, double );
extern void cg_06(pois_fnc *, bicg_fnc *, double *);
extern void cg_07(pois_fnc *, bicg_fnc *, double );


void calc_dp_mgcg(int level, pois_fnc *pois, bicg_fnc *bicg, 
	double ***dpp, double ***div, double ***res,
	int ite3, int ite2, int ite1, double cr, double emax, int *ans)
{
	int ii, mm;
	double err, err0;
	double cc0, cc1;
	double alp, bet;
	
	
	// mk_rs(para.ny >> 0, para.nx >> 0, &pois[0], dpp[0], div[0], res[0]);
	// err0 = l2norm(res[0]);
	err0 = l2norm(div[0]);
	
	// init0(para.ny, para.nx, dpp[0]);
	calc_dp_mgsor(level, pois, dpp, div, res, 1, ite2, ite1, cr, emax, &ii);
	cg_01(pois, bicg, dpp[0], div[0]);
	init0(para.nx, para.ny, bicg->rt[0]);
	calc_dp_mgsor(level, pois, bicg->rt, bicg->rr, res, 0, ite2, ite1, cr, emax, &ii);
	cg_02(pois, bicg, &cc0);
	
	mm = 1;
	err = 1.0;
	while(err > emax & mm <= ite3){
		cg_03(pois, bicg);
		cg_04(pois, bicg, &alp);
		alp = cc0 / (alp+1.0e-99);
		cg_05(pois, bicg, dpp[0], alp);
		
		err  = l2norm(bicg->rr[0])/err0;
		if(err < emax) break;
		
		init0(para.ny, para.nx, bicg->rt[0]);
		calc_dp_mgsor(level, pois, bicg->rt, bicg->rr, res, 0, ite2, ite1, cr, emax, &ii);
		cg_06(pois, bicg, &cc1);
		bet = cc1 / (cc0 + 1.0e-99);
		cc0 = cc1;
		cg_07(pois, bicg, bet);
		mm++;
	}
	// printf("mgcg mm = %4d  err = %le\n", mm, err);
	
	*ans = mm;
}


void cg_01(pois_fnc *pois, bicg_fnc *bicg, double **dpp, double **div)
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

void cg_02(pois_fnc *pois, bicg_fnc *bicg, double *sum)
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
		bicg->pp[jj][ii] = bicg->rt[0][jj][ii];
		
		tmp += bicg->rr[0][jj][ii] * bicg->rt[0][jj][ii];
	}
	}
	
	*sum = tmp;
}

void cg_03(pois_fnc *pois, bicg_fnc *bicg)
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

void cg_04(pois_fnc *pois, bicg_fnc *bicg, double *sum)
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
		tmp += bicg->pp[jj][ii] * bicg->ap[0][jj][ii];
	}
	}
	
	*sum = tmp;
}

void cg_05(pois_fnc *pois, bicg_fnc *bicg, double **dpp, double alp)
{
	size_t ii, jj;
	size_t ex = para.nx+2;
	size_t ey = para.ny+2;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(ex, ey, pois, bicg, dpp, alp)
	#endif
	for(jj=2; jj<ey; jj++){
	for(ii=2; ii<ex; ii++){
		dpp        [jj][ii] += alp * bicg->pp   [jj][ii];
		bicg->rr[0][jj][ii] -= alp * bicg->ap[0][jj][ii];
	}
	}
}

void cg_06(pois_fnc *pois, bicg_fnc *bicg, double *sum)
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
		tmp += bicg->rr[0][jj][ii] * bicg->rt[0][jj][ii];
	}
	}
	
	*sum = tmp;
}

void cg_07(pois_fnc *pois, bicg_fnc *bicg, double bet)
{
	size_t ii, jj;
	size_t ex = para.nx+2;
	size_t ey = para.ny+2;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(ex, ey, pois, bicg, bet)
	#endif
	for(jj=2; jj<ey; jj++){
	for(ii=2; ii<ex; ii++){
		bicg->pp[jj][ii] = +       bicg->rt[0][jj][ii]
						   + bet * bicg->pp   [jj][ii];
	}
	}
}

