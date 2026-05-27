# include "watasys.h"
# include "watafnc.h"


void calc_dp_mgsor(int level, pois_fnc *pois, 
	double ***dpp, double ***div, double ***res,
	int ws, int ite2, int ite1, double cr, double emax, int *ans)
{
	int mm, lv, lv2;
	double err, err0;
	
	
	mk_rs(para.ny >> 0, para.nx >> 0, &pois[0], dpp[0], div[0], res[0]);
	err0 = l2norm(res[0]);
	// printf("kk = %3d \t   err0= %le\n", 0, err0);
	init0(para.ny, para.nx, res[0]);
	
	if(ws == 1){
		
		for(lv = 0; lv < level-1; lv ++){
			mk_dd(para.ny >> (lv+1), para.nx >> (lv+1), div[lv  ], div[lv+1]);
		}
		
		init0(para.ny >> (level-1), para.nx >> (level-1), dpp[level-1]);
		
		for(lv2 = level-1; lv2 > 0; lv2 --){
			
			/* multi grid SOR */
			for(lv = lv2; lv < level-1; lv ++){
				solpp(para.ny >>  lv   , para.nx >>  lv   , &pois[lv  ], dpp[lv], div[lv], ite1, cr, emax, &err);
				mk_rs(para.ny >>  lv   , para.nx >>  lv   , &pois[lv  ], dpp[lv], div[lv], res[lv]);
				mk_dd(para.ny >> (lv+1), para.nx >> (lv+1),   res[lv  ], div[lv+1]);
				init0(para.ny >> (lv+1), para.nx >> (lv+1),   dpp[lv+1]);
			}
			
			solpp(para.ny >> lv, para.nx >> lv, &pois[lv], dpp[lv], div[lv], ite1, cr, emax, &err);
			
			for(lv = level-2; lv >= lv2; lv--){
				mk_uu(para.ny >> lv, para.nx >> lv, dpp[lv+1], dpp[lv]);
				solpp(para.ny >> lv, para.nx >> lv, &pois[lv], dpp[lv], div[lv], ite1, cr, emax, &err);
			}
			/* multi grid SOR */
		
			mk_u2(para.ny >> (lv2-1), para.nx >> (lv2-1), dpp[lv2], dpp[lv2-1]);
			mk_rs(para.ny >> lv2, para.nx >> lv2, &pois[lv2], dpp[lv2], div[lv2], res[lv2]);
			err = l2norm(res[0])/err0;
			// printf("k0 = %3d \t   err = %le\n", -lv2, err);
		}
	}
	
	
	mm = 1;
	err = 1.0;
	while(err > emax &mm <= ite2){
			
		/* multi grid SOR */
		for(lv = 0; lv < level-1; lv ++){
			solpp(para.ny >>  lv   , para.nx >>  lv   , &pois[lv  ], dpp[lv], div[lv], ite1, cr, emax, &err);
			mk_rs(para.ny >>  lv   , para.nx >>  lv   , &pois[lv  ], dpp[lv], div[lv], res[lv]);
			mk_dd(para.ny >> (lv+1), para.nx >> (lv+1),   res[lv  ], div[lv+1]);
			init0(para.ny >> (lv+1), para.nx >> (lv+1),   dpp[lv+1]);
		}
		
		solpp(para.ny >> lv, para.nx >> lv, &pois[lv], dpp[lv], div[lv], ite1, cr, emax, &err);
		
		for(lv = level-2; lv >= 0; lv--){
			mk_uu(para.ny >> lv, para.nx >> lv, dpp[lv+1], dpp[lv]);
			solpp(para.ny >> lv, para.nx >> lv, &pois[lv], dpp[lv], div[lv], ite1, cr, emax, &err);
		}
		/* multi grid SOR */
		
		// /* standard SOR */
		// solpp(para.ny >> 0, para.nx >> 0, &pois[0], dpp[0], div[0], 100, 1.95, emax, &err);
		// /* standard SOR */
		
		mk_rs(para.ny >> 0, para.nx >> 0, &pois[0], dpp[0], div[0], res[0]);
		err = l2norm(res[0])/(err0+1e-99);
		// printf("err =%le\n",err);
		mm++;
	}	
	// printf("mm = %3d \t   err = %le\n", mm, err);
	
	*ans = mm;
}

void mkpoi(pois_fnc *pois, double ***phia, double **phir, double **phim)
{
	int ii, jj, lv;
	int ex, ey;
	double dx, dy;
	double hhxm, hhxp;
	double hhym, hhyp;
	
	
	ex = para.nx + 4;
	ey = para.ny + 4;
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(ex, ey, phia, phir, phim)
	#endif
	for(jj=0; jj < ey; jj++){
	for(ii=0; ii < ex; ii++){
		phia[0][jj][ii] = phir[jj][ii]+phim[jj][ii];
	}
	}
	bound(para.ny, para.nx, phia[0]);
	
	ex = para.nx + 2;
	ey = para.ny + 2;
	
	for(lv=0; lv<para.level-1; lv++){
		mk_dd(para.ny >> (lv+1), para.nx >> (lv+1), phia[lv  ], phia[lv+1]);
	}
	
	for(lv=0; lv<para.level; lv++){
		dx = 1.0/(double)(para.nx >> lv);
		dy = 1.0/(double)(para.ny >> lv);
		ex = (para.nx >> lv) + 2;
		ey = (para.ny >> lv) + 2;
		#ifdef _OPENMP
		#pragma omp parallel for \
		default(none) \
		private(ii, jj) \
		private(hhxm, hhxp, hhym, hhyp) \
		shared(para,lv, ex, ey, dx, dy, pois, phia)
		#endif
		for(jj=2; jj < ey; jj++){
		for(ii=2; ii < ex; ii++){
			hhxm = MAX(MIN((phia[lv][jj  ][ii-1] + phia[lv][jj  ][ii  ])*0.5,1.0-1.0e-9),1.0e-9);
			hhxp = MAX(MIN((phia[lv][jj  ][ii  ] + phia[lv][jj  ][ii+1])*0.5,1.0-1.0e-9),1.0e-9);
			hhym = MAX(MIN((phia[lv][jj-1][ii  ] + phia[lv][jj  ][ii  ])*0.5,1.0-1.0e-9),1.0e-9);
			hhyp = MAX(MIN((phia[lv][jj  ][ii  ] + phia[lv][jj+1][ii  ])*0.5,1.0-1.0e-9),1.0e-9);
			
			pois[lv].xm[jj][ii] = +para.idx*para.idx/(1 << (lv*2))*(1.0-hhxm);
			pois[lv].xp[jj][ii] = +para.idx*para.idx/(1 << (lv*2))*(1.0-hhxp);
			pois[lv].ym[jj][ii] = +para.idy*para.idy/(1 << (lv*2))*(1.0-hhym);
			pois[lv].yp[jj][ii] = +para.idy*para.idy/(1 << (lv*2))*(1.0-hhyp);
			pois[lv].cc[jj][ii] = -pois[lv].xm[jj][ii]
								  -pois[lv].xp[jj][ii]
								  -pois[lv].ym[jj][ii]
								  -pois[lv].yp[jj][ii];
			
			if(ii==2){
				pois[lv].cc[jj][ii]+= pois[lv].xm[jj][ii];
				pois[lv].xm[jj][ii] = 0.0;
			}
			if(ii==ex - 1){
				pois[lv].cc[jj][ii]+= pois[lv].xp[jj][ii];
				pois[lv].xp[jj][ii] = 0.0;
			}
			if(jj==2){
				pois[lv].cc[jj][ii]+= pois[lv].ym[jj][ii];
				pois[lv].ym[jj][ii] = 0.0;
			}
			if(jj==ey - 1){
				pois[lv].cc[jj][ii]+= pois[lv].yp[jj][ii];
				pois[lv].yp[jj][ii] = 0.0;
			}
			
			pois[lv].ic[jj][ii] = -1.0/pois[lv].cc[jj][ii];
		}
		}
		
	}
	
}

void init0(int ny, int nx, double **data)
{
	size_t ii, jj;
	int ex=nx+2;
	int ey=ny+2;
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(ex,ey,data)
	#endif
	for(jj=2; jj<ey; jj++){
	for(ii=2; ii<ex; ii++){
		data[jj][ii] = 0.0;
	}
	}
}

void solpp(int ny, int nx, pois_fnc *pois, double **dpp, double **div, int ite, double cr, double emax, double *err)
{
	int ii, jj, kk, it;
	double tmp, eps;
	
	int sx[4]={0,1,1,0};
	int sy[4]={0,1,0,1};
	int ex=nx+2;
	int ey=ny+2;
	
	
	it = 0;
	eps = 1.0;
	while(eps > emax && it < ite){
		
		// eps = 0.0;
		/* RB SOR */
		for(kk=0; kk<4; kk++){
			#ifdef _OPENMP
			#pragma omp parallel for \
			default(none) \
			private(ii, jj, tmp) \
			shared(kk, ex, ey, pois, dpp, div, cr, sx, sy)
			#endif
			for(jj = 2+sy[kk]; jj < ey; jj++){
			for(ii = 2+sx[kk]; ii < ex; ii++){
				// tmp = dpp[jj][ii];
				dpp[jj][ii] += ((+ dpp[jj-1][ii  ] * pois->ym[jj][ii]
								 + dpp[jj  ][ii-1] * pois->xm[jj][ii]
								 + dpp[jj  ][ii+1] * pois->xp[jj][ii]
								 + dpp[jj+1][ii  ] * pois->yp[jj][ii]
								 - div[jj  ][ii  ]                   )*pois->ic[jj][ii]
								 - dpp[jj  ][ii  ]                   )*cr;
				// tmp = 1.0 - dpp[jj][ii]/(tmp+1.0e-99);
				// eps += tmp*tmp;
			}
			}
		}
		
		// eps = sqrt(eps/(double)(para.nx*para.ny));
		
		it ++;
	}
	
	bound(ny, nx, dpp);
	
	// printf("jj = %4d  eps = %le\n", it, eps);
	*err = eps;
}

void mk_dd(int ny, int nx, double **data00, double **data01)
{
	int ii, jj;
	int ex=nx+2;
	int ey=ny+2;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(ex,ey,data00,data01)
	#endif
	for(jj=2; jj<ey; jj++){
	for(ii=2; ii<ex; ii++){
		data01[jj][ii] = +0.25*data00[((jj - 2) << 1) + 2][((ii - 2) << 1) + 2]
						 +0.25*data00[((jj - 2) << 1) + 2][((ii - 2) << 1) + 3]
						 +0.25*data00[((jj - 2) << 1) + 3][((ii - 2) << 1) + 2]
						 +0.25*data00[((jj - 2) << 1) + 3][((ii - 2) << 1) + 3];
	}
	}
	
	bound(ny, nx, data01);
}

void mk_uu(int ny, int nx, double **data00, double **data01)
{
	int ii,jj;
	int ex=nx+2;
	int ey=ny+2;


	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii,jj) \
	shared(ex,ey,data00,data01)
	#endif
	for(jj=2; jj<ey; jj++){
	for(ii=2; ii<ex; ii++){
		data01[jj  ][ii  ] += data00[((jj - 2) >> 1) + 2][((ii - 2) >> 1) + 2];
	}
	}

	// int ti,tj;
	// #ifdef _OPENMP
	// #pragma omp parallel for \
	// default(none) \
	// private(ii,jj, ti, tj) \
	// shared(ex,ey,data00,data01)
	// #endif
	// for(jj=2; jj<ey; jj+=2){
	// for(ii=2; ii<ex; ii+=2){

		// ti = ((ii - 2) >> 1) + 2;
		// tj = ((jj - 2) >> 1) + 2;

		// data01[jj  ][ii  ] += ( + 1.0*data00[tj - 1][ti - 1]
								// + 3.0*data00[tj - 1][ti    ]
								// + 3.0*data00[tj    ][ti - 1]
								// + 9.0*data00[tj    ][ti    ])/16.0;
		// data01[jj  ][ii+1] += ( + 3.0*data00[tj - 1][ti    ]
								// + 1.0*data00[tj - 1][ti + 1]
								// + 9.0*data00[tj    ][ti    ]
								// + 3.0*data00[tj    ][ti + 1])/16.0;
		// data01[jj+1][ii  ] += ( + 3.0*data00[tj    ][ti - 1]
								// + 9.0*data00[tj    ][ti    ]
								// + 1.0*data00[tj + 1][ti - 1]
								// + 3.0*data00[tj + 1][ti    ])/16.0;
		// data01[jj+1][ii+1] += ( + 9.0*data00[tj    ][ti    ]
								// + 3.0*data00[tj    ][ti + 1]
								// + 3.0*data00[tj + 1][ti    ]
								// + 1.0*data00[tj + 1][ti + 1])/16.0;
	// }
	// }

	bound(ny, nx, data01);
}

void mk_u2(int ny, int nx, double **data00, double **data01)
{
	int ii,jj;
	int ex=nx+2;
	int ey=ny+2;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii,jj) \
	shared(ex,ey,data00,data01)
	#endif
	for(jj=2; jj<ey; jj++){
	for(ii=2; ii<ex; ii++){
		data01[jj  ][ii  ] = data00[((jj - 2) >> 1) + 2][((ii - 2) >> 1) + 2];
	}
	}
}

void mk_rs(int ny, int nx, pois_fnc *pois, double **dpp, double **div, double **res)
{
	int ii, jj;
	int ex=nx+2;
	int ey=ny+2;
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(ex,ey,pois, dpp, div, res)
	#endif
	for(jj=2; jj<ey; jj++){
	for(ii=2; ii<ex; ii++){
		res[jj][ii] = div[jj  ][ii  ]
				   -(+dpp[jj-1][ii  ] * pois->ym[jj][ii]
				     +dpp[jj  ][ii-1] * pois->xm[jj][ii]
				     +dpp[jj  ][ii  ] * pois->cc[jj][ii]
				     +dpp[jj  ][ii+1] * pois->xp[jj][ii]
				     +dpp[jj+1][ii  ] * pois->yp[jj][ii]);
	}
	}
	
	bound(ny, nx, res);
}

double l2norm(double **data)
{
	int ii, jj;
	double err=0.0;
	int ex=para.nx+2;
	int ey=para.ny+2;
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj) \
	shared(ex,ey,data) \
	reduction(+:err)
	#endif
	for(jj=2; jj<ey; jj++){
	for(ii=2; ii<ex; ii++){
		err += data[jj][ii]*data[jj][ii];
	}
	}
	
	err = sqrt(err/(double)(para.nx*para.ny));
	
	return(err);
}

void bound(int ny, int nx, double **data)
{
	size_t ii, jj;
	
	for(jj=2; jj<ny+2; jj++){
		data[jj][0   ] = data[jj][   3];
		data[jj][1   ] = data[jj][   2];
		data[jj][nx+2] = data[jj][nx+1];
		data[jj][nx+3] = data[jj][nx  ];
	}
	for(ii=2; ii<nx+2; ii++){
		data[0   ][ii] = data[   3][ii];
		data[1   ][ii] = data[   2][ii];
		data[ny+2][ii] = data[ny+1][ii];
		data[ny+3][ii] = data[ny  ][ii];
	}
}



