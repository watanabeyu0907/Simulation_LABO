

// void calc_fp(coord *vv, coord *uu, double **pp, double **phit, double **dl, double **lv, 
// 			coord1 *yyy, coord1 *vvv, double *omg,
// 			coord1 *fsf, double *fsm)

void calc_fp(coord *vv,   coord *uu, double **pp, double **phit, double **dl, double **lv,
			coord1 *yyy,  coord1 *vvv, double *omg,
			coord1 *ff3,  double *fm3,
			coord1 *pf3,  double *pm3,
			coord1 *vf3,  double *vm3,
			tensor *ss,   tensor *tau,
			tensor *sse,  tensor *taue,
			coord  *afp,  double **amp,
			coord  *afv,  double **amv,
			coord  *afpe, double **ampe,
			coord  *afve, double **amve)		
{
	int ii, jj, kk ;
	int ex, ey;
	double tq_prs, fx_prs, fy_prs;
	double tq_vis, fx_vis, fy_vis;
	// double atqp=0.0, afxp=0.0, afyp=0.0;
	// double atqv=0.0, afxv=0.0, afyv=0.0;
	
	double dhdx, dhdy;
	double dudx, dudy;
	double dvdx, dvdy;
	double velx, vely;
	
	double ph, mu, mu1, mu2;
	
	double pp_sum=0.0, dlt_sum=0.0, lv_sum=0.0;
	double dhdx_sum=0.0, dhdx_dlt_sum=0.0;
	double dhdy_sum=0.0, dhdy_dlt_sum=0.0; 

	double pp_sum_if=0.0, dlt_sum_if=0.0, lv_sum_if=0.0;
	double dhdx_sum_if=0.0, dhdx_dlt_sum_if=0.0;
	double dhdy_sum_if=0.0, dhdy_dlt_sum_if=0.0; 	

	double rx, ry;


	ex = para.nx+2;
	ey = para.ny+2;
	mu1 = para.mu1;
	mu2 = para.mu2;
	

	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj, kk, dhdx, dhdy, dudx, dudy, dvdx, dvdy, velx, vely) \
	private(tq_prs, fx_prs, fy_prs, tq_vis, fx_vis, fy_vis) \
	private(ph, mu) \
	private(rx, ry) \
	shared(ex, ey, para, vv, uu, pp, phit, mu1, mu2, dl, lv,fsf,fsm,yyy) \
	shared(pp_sum,dlt_sum,lv_sum,dhdx_sum,dhdx_dlt_sum,dhdy_sum,dhdy_dlt_sum) \
	shared(pp_sum_if,dlt_sum_if,lv_sum_if,dhdx_sum_if,dhdx_dlt_sum_if,dhdy_sum_if,dhdy_dlt_sum_if) \
	reduction(+:atqp, afxp, afyp, atqv, afxv, afyv) 
	#endif
	for(kk=0; kk<para.np; kk++){
	
		for(jj=2; jj<ey; jj++){
		for(ii=2; ii<ex; ii++){
			
			tq_prs = 0.0;	fx_prs = 0.0;	fy_prs = 0.0;
			tq_vis = 0.0;	fx_vis = 0.0;	fy_vis = 0.0;
			#pragma region pressure_term
			// pp11
			// 1
			rx     =  -((double)jj - 1.5)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0)-yyy->yy[kk];
			dhdx   = (-lv[jj  ][ii-1] + lv[jj  ][ii  ])*para.idx;
			tq_prs+= - rx * dhdx * pp[jj][ii] * para.ro1 * 0.5;
			fx_prs+= -      dhdx * pp[jj][ii] * para.ro1 * 0.5;

			// 2
			rx     =  -((double)jj - 1.5)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0)-yyy->yy[kk];
			dhdx   = (-lv[jj  ][ii  ] + lv[jj  ][ii+1])*para.idx; 
			tq_prs+= - rx * dhdx * pp[jj][ii] * para.ro1 * 0.5;
			fx_prs+= -      dhdx * pp[jj][ii] * para.ro1 * 0.5;
			
			// pp22
			// 1
			ry = + ((double)ii - 1.5)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0)-yyy->xx[kk];
			dhdy   = (-lv[jj-1][ii  ] + lv[jj  ][ii  ])*para.idy;
			tq_prs+= - ry * dhdy * pp[jj][ii] * para.ro1 * 0.5;
			fy_prs+= -      dhdy * pp[jj][ii] * para.ro1 * 0.5;

			// 2
			ry = + ((double)ii - 1.5)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0)-yyy->xx[kk];
			dhdy   = (-lv[jj  ][ii  ] + lv[jj+1][ii  ])*para.idy; 
			tq_prs+= - ry * dhdy * pp[jj][ii] * para.ro1 * 0.5;
			fy_prs+= -      dhdy * pp[jj][ii] * para.ro1 * 0.5;
			#pragma endregion pressure_term

			#pragma region viscous_term
			// ss11	
			// 1
			ph = 0.5*(	+phit[jj  ][ii-1]
						+phit[jj  ][ii  ]);
			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
			// velx   =  vv->xx[jj  ][ii-1];
			rx     = - ((double)jj - 1.5)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0)-yyy->yy[kk];
			dudx   = (uu->xx[jj  ][ii  ] - uu->xx[jj  ][ii-1])*para.idx;
			dhdx   = (-lv[jj  ][ii-1] +  lv[jj  ][ii  ])*para.idx; 
			tq_vis+= rx * dhdx * dudx * mu;
			fx_vis+=      dhdx * dudx * mu;		
			// 2
			ph = 0.5*(	+phit[jj  ][ii  ]
						+phit[jj  ][ii+1]);
			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
			// velx   =  vv->xx[jj  ][ii  ];
			rx     = - ((double)jj - 1.5)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0)-yyy->yy[kk];
			dudx   = (uu->xx[jj  ][ii  ] - uu->xx[jj  ][ii-1])*para.idx;
			dhdx   = (-lv[jj  ][ii  ] +  lv[jj  ][ii+1])*para.idx;

			tq_vis+= rx * dhdx * dudx * mu;
			fx_vis+=      dhdx * dudx * mu;
			
			// ss22
			// 1
			ph = 0.5*(	+phit[jj-1][ii  ]
						+phit[jj  ][ii  ]);
			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
			// vely   =  vv->yy[jj-1][ii  ];
			ry = + ((double)ii - 1.5)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0)-yyy->xx[kk];
			dvdy   = (uu->yy[jj  ][ii  ] - uu->yy[jj-1][ii  ])*para.idy;
			dhdy   = (-lv[jj-1][ii  ] +  lv[jj  ][ii  ])*para.idy;
			tq_vis+= ry * dhdy * dvdy * mu;	
			fy_vis+=        dhdy * dvdy * mu;	
			// 2
			ph = 0.5*(	+phit[jj  ][ii  ]
						+phit[jj+1][ii  ]);
			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
			// vely   =  vv->yy[jj  ][ii  ];
			ry = + ((double)ii - 1.5)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0)-yyy->xx[kk];
			dvdy   = (uu->yy[jj  ][ii  ] - uu->yy[jj-1][ii  ])*para.idy;
			dhdy   = (-lv[jj  ][ii  ] +  lv[jj+1][ii  ])*para.idy; 
			tq_vis+= ry * dhdy * dvdy * mu;
			fy_vis+=        dhdy * dvdy * mu;		
			
			// ss12
			// 1
			ph = 0.25*(	+phit[jj-1][ii-1]
						+phit[jj-1][ii  ]
						+phit[jj  ][ii-1]
						+phit[jj  ][ii  ]);
			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
			// velx   = ( vv->xx[jj-1][ii-1] + vv->xx[jj  ][ii-1])*0.5;
			rx     = -((double)jj - 2.0)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0)-yyy->yy[kk];
			dudy   = (-uu->xx[jj-1][ii-1] + uu->xx[jj  ][ii-1])*para.idy;
			dvdx   = (-uu->yy[jj-1][ii-1] + uu->yy[jj-1][ii  ])*para.idx;
			dhdy   = ( -lv[jj-1][ii  ] +  lv[jj  ][ii  ])*para.idy;
			tq_vis+= rx * dhdy * (dudy + dvdx) * mu * 0.25;
			fx_vis+=        dhdy * (dudy + dvdx) * mu * 0.25;
			// 2
			ph = 0.25*(	+phit[jj-1][ii  ]
						+phit[jj-1][ii+1]
						+phit[jj  ][ii  ]
						+phit[jj  ][ii+1]);
			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
			// velx   = ( vv->xx[jj-1][ii  ] + vv->xx[jj  ][ii  ])*0.5;
			rx     = - ((double)jj - 2.0)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0)-yyy->yy[kk];
			dudy   = (-uu->xx[jj-1][ii  ] + uu->xx[jj  ][ii  ])*para.idy;
			dvdx   = (-uu->yy[jj-1][ii  ] + uu->yy[jj-1][ii+1])*para.idx;
			dhdy   = ( -lv[jj-1][ii  ] +  lv[jj  ][ii  ])*para.idy;
			tq_vis+= rx * dhdy * (dudy + dvdx) * mu * 0.25;
			fx_vis+=        dhdy * (dudy + dvdx) * mu * 0.25;
			// 3
			ph = 0.25*(	+phit[jj  ][ii-1]
						+phit[jj  ][ii  ]
						+phit[jj+1][ii-1]
						+phit[jj+1][ii  ]);
			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
			// velx   = ( vv->xx[jj  ][ii-1] + vv->xx[jj+1][ii-1])*0.5;
			rx     = - ((double)jj - 1.0)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0)-yyy->yy[kk];
			dudy   = (-uu->xx[jj  ][ii-1] + uu->xx[jj+1][ii-1])*para.idy;
			dvdx   = (-uu->yy[jj  ][ii-1] + uu->yy[jj  ][ii  ])*para.idx;
			dhdy   = ( -lv[jj  ][ii  ] +  lv[jj+1][ii  ])*para.idy;
			tq_vis+= rx * dhdy * (dudy + dvdx) * mu * 0.25;
			fx_vis+=        dhdy * (dudy + dvdx) * mu * 0.25;
			// 4
			ph = 0.25*(	+phit[jj  ][ii  ]
						+phit[jj  ][ii+1]
						+phit[jj+1][ii  ]
						+phit[jj+1][ii+1]);
			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
			rx     = - ((double)jj - 1.0)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0)-yyy->yy[kk];
			dudy   = (-uu->xx[jj  ][ii  ] + uu->xx[jj+1][ii  ])*para.idy;
			dvdx   = (-uu->yy[jj  ][ii  ] + uu->yy[jj  ][ii+1])*para.idx;
			dhdy   = ( -lv[jj  ][ii  ] +  lv[jj+1][ii  ])*para.idy;
			tq_vis+= rx * dhdy * (dudy + dvdx) * mu * 0.25;
			fx_vis+=        dhdy * (dudy + dvdx) * mu * 0.25;
			
			// ss21
			// 1
			ph = 0.25*(	+phit[jj-1][ii-1]
						+phit[jj-1][ii  ]
						+phit[jj  ][ii-1]
						+phit[jj  ][ii  ]);
			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
			ry = + ((double)ii - 2.0)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0)-yyy->xx[kk];
			dudy   = (-uu->xx[jj-1][ii-1] + uu->xx[jj  ][ii-1])*para.idy;
			dvdx   = (-uu->yy[jj-1][ii-1] + uu->yy[jj-1][ii  ])*para.idx;
			dhdx   = ( -lv[jj  ][ii-1] +  lv[jj  ][ii  ])*para.idx;
			tq_vis+= ry * dhdx * (dudy + dvdx) * mu * 0.25;
			fy_vis+=        dhdx * (dudy + dvdx) * mu * 0.25;
			// 2
			ph = 0.25*(	+phit[jj-1][ii  ]
						+phit[jj-1][ii+1]
						+phit[jj  ][ii  ]
						+phit[jj  ][ii+1]);
			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
			vely   = ( vv->yy[jj-1][ii  ] + vv->yy[jj-1][ii+1])*0.5;
			ry = + ((double)ii - 1.0)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0)-yyy->xx[kk];
			dudy   = (-uu->xx[jj-1][ii  ] + uu->xx[jj  ][ii  ])*para.idy;
			dvdx   = (-uu->yy[jj-1][ii  ] + uu->yy[jj-1][ii+1])*para.idx;
			dhdx   = ( -lv[jj  ][ii  ] +  lv[jj  ][ii+1])*para.idx;
			tq_vis+= ry * dhdx * (dudy + dvdx) * mu * 0.25;
			fy_vis+=        dhdx * (dudy + dvdx) * mu * 0.25;
			// 3
			ph = 0.25*(	+phit[jj  ][ii-1]
						+phit[jj  ][ii  ]
						+phit[jj+1][ii-1]
						+phit[jj+1][ii  ]);
			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
			// vely   = ( vv->yy[jj  ][ii-1] + vv->yy[jj  ][ii  ])*0.5;
			ry = + ((double)ii - 2.0)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0)-yyy->xx[kk];
			dudy   = (-uu->xx[jj  ][ii-1] + uu->xx[jj+1][ii-1])*para.idy;
			dvdx   = (-uu->yy[jj  ][ii-1] + uu->yy[jj  ][ii  ])*para.idx;
			dhdx   = ( -lv[jj  ][ii-1] +  lv[jj  ][ii  ])*para.idx;
			tq_vis+= ry * dhdx * (dudy + dvdx) * mu * 0.25;
			fy_vis+=        dhdx * (dudy + dvdx) * mu * 0.25;
			// 4
			ph = 0.25*(	+phit[jj  ][ii  ]
						+phit[jj  ][ii+1]
						+phit[jj+1][ii  ]
						+phit[jj+1][ii+1]);
			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
			ry = + ((double)ii - 1.0)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0)-yyy->xx[kk];
			dudy   = (-uu->xx[jj  ][ii  ] + uu->xx[jj+1][ii  ])*para.idy;
			dvdx   = (-uu->yy[jj  ][ii  ] + uu->yy[jj  ][ii+1])*para.idx;
			dhdx   = ( -lv[jj  ][ii  ] +  lv[jj  ][ii+1])*para.idx;
			tq_vis+= ry * dhdx * (dudy + dvdx) * mu * 0.25;
			fy_vis+=      dhdx * (dudy + dvdx) * mu * 0.25;
			#pragma endregion viscous_term

			
			#pragma region accumulation
	   
			atqp += tq_prs*(para.dx*para.dy) * dl[jj][ii];
			afxp += fx_prs*(para.dx*para.dy) * dl[jj][ii];
			afyp += fy_prs*(para.dx*para.dy) * dl[jj][ii];

			atqv += tq_vis*(para.dx*para.dy) * dl[jj][ii];
			afxv += fx_vis*(para.dx*para.dy) * dl[jj][ii];
			afyv += fy_vis*(para.dx*para.dy) * dl[jj][ii];
			#pragma endregion accumulation



						
			
		}
	}


		

	fsf->xx[kk] = -afxp-afxv;
	fsf->yy[kk] = -afyp-afyv;
	fsm[kk]     = -atqp-atqv;

}
}


// ORIGIN 20250519
// void calc_fp(coord *vv, coord *uu, double **pp, double **phit, double **dl, double **lv, 
// 			coord1 *yyy, coord1 *vvv, double *omg,
// 			coord1 *fsf, double *fsm)
// {
// 	int ii, jj, kk ;
// 	int ex, ey;
// 	double tq_prs, fx_prs, fy_prs;
// 	double tq_vis, fx_vis, fy_vis;
// 	double atqp=0.0, afxp=0.0, afyp=0.0;
// 	double atqv=0.0, afxv=0.0, afyv=0.0;
	
// 	double dhdx, dhdy;
// 	double dudx, dudy;
// 	double dvdx, dvdy;
// 	double velx, vely;
	
// 	double ph, mu, mu1, mu2;
	
// 	double pp_sum=0.0, dlt_sum=0.0, lv_sum=0.0;
// 	double dhdx_sum=0.0, dhdx_dlt_sum=0.0;
// 	double dhdy_sum=0.0, dhdy_dlt_sum=0.0; 

// 	double pp_sum_if=0.0, dlt_sum_if=0.0, lv_sum_if=0.0;
// 	double dhdx_sum_if=0.0, dhdx_dlt_sum_if=0.0;
// 	double dhdy_sum_if=0.0, dhdy_dlt_sum_if=0.0; 	

// 	double rx, ry;


// 	ex = para.nx+2;
// 	ey = para.ny+2;
// 	mu1 = para.mu1;
// 	mu2 = para.mu2;
	

// 	#ifdef _OPENMP
// 	#pragma omp parallel for \
// 	default(none) \
// 	private(ii, jj, kk, dhdx, dhdy, dudx, dudy, dvdx, dvdy, velx, vely) \
// 	private(tq_prs, fx_prs, fy_prs, tq_vis, fx_vis, fy_vis) \
// 	private(ph, mu) \
// 	private(rx, ry) \
// 	shared(ex, ey, para, vv, uu, pp, phit, mu1, mu2, dl, lv,fsf,fsm,yyy) \
// 	shared(pp_sum,dlt_sum,lv_sum,dhdx_sum,dhdx_dlt_sum,dhdy_sum,dhdy_dlt_sum) \
// 	shared(pp_sum_if,dlt_sum_if,lv_sum_if,dhdx_sum_if,dhdx_dlt_sum_if,dhdy_sum_if,dhdy_dlt_sum_if) \
// 	reduction(+:atqp, afxp, afyp, atqv, afxv, afyv) 
// 	#endif
// 	for(kk=0; kk<para.np; kk++){
	
// 		for(jj=2; jj<ey; jj++){
// 		for(ii=2; ii<ex; ii++){
			
// 			tq_prs = 0.0;	fx_prs = 0.0;	fy_prs = 0.0;
// 			tq_vis = 0.0;	fx_vis = 0.0;	fy_vis = 0.0;
			
// 			// pp11
// 			// 1
// 			// velx   =  vv->xx[jj  ][ii-1];
// 			rx     =  -((double)jj - 1.5)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0)-yyy->yy[kk];
// 			dhdx   = (-lv[jj  ][ii-1] + lv[jj  ][ii  ])*para.idx;
// 			tq_prs+= - rx * dhdx * pp[jj][ii] * para.ro1 * 0.5;
// 			fx_prs+= -      dhdx * pp[jj][ii] * para.ro1 * 0.5;

// 			// 2
// 			// velx   =  vv->xx[jj  ][ii  ];
// 			rx     =  -((double)jj - 1.5)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0)-yyy->yy[kk];
// 			dhdx   = (-lv[jj  ][ii  ] + lv[jj  ][ii+1])*para.idx; 
// 			tq_prs+= - rx * dhdx * pp[jj][ii] * para.ro1 * 0.5;
// 			fx_prs+= -      dhdx * pp[jj][ii] * para.ro1 * 0.5;
			
// 			// pp22
// 			// 1
// 			// vely   =  vv->yy[jj-1][ii  ];
// 			ry = + ((double)ii - 1.5)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0)-yyy->xx[kk];
// 			dhdy   = (-lv[jj-1][ii  ] + lv[jj  ][ii  ])*para.idy;
// 			tq_prs+= - ry * dhdy * pp[jj][ii] * para.ro1 * 0.5;
// 			fy_prs+= -      dhdy * pp[jj][ii] * para.ro1 * 0.5;

// 			// 2
// 			// vely   =  vv->yy[jj  ][ii  ];
// 			ry = + ((double)ii - 1.5)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0)-yyy->xx[kk];
// 			dhdy   = (-lv[jj  ][ii  ] + lv[jj+1][ii  ])*para.idy; 
// 			tq_prs+= - ry * dhdy * pp[jj][ii] * para.ro1 * 0.5;
// 			fy_prs+= -      dhdy * pp[jj][ii] * para.ro1 * 0.5;


// 			// ss11		
// 			// 1
// 			ph = 0.5*(	+phit[jj  ][ii-1]
// 						+phit[jj  ][ii  ]);
// 			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
// 			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
// 			// velx   =  vv->xx[jj  ][ii-1];
// 			rx     = - ((double)jj - 1.5)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0)-yyy->yy[kk];
// 			dudx   = (uu->xx[jj  ][ii  ] - uu->xx[jj  ][ii-1])*para.idx;
// 			dhdx   = (-lv[jj  ][ii-1] +  lv[jj  ][ii  ])*para.idx; 
// 			tq_vis+= rx * dhdx * dudx * mu;
// 			fx_vis+=        dhdx * dudx * mu;		
// 			// 2
// 			ph = 0.5*(	+phit[jj  ][ii  ]
// 						+phit[jj  ][ii+1]);
// 			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
// 			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
// 			// velx   =  vv->xx[jj  ][ii  ];
// 			rx     = - ((double)jj - 1.5)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0)-yyy->yy[kk];
// 			dudx   = (uu->xx[jj  ][ii  ] - uu->xx[jj  ][ii-1])*para.idx;
// 			dhdx   = (-lv[jj  ][ii  ] +  lv[jj  ][ii+1])*para.idx;
// 			tq_vis+= rx * dhdx * dudx * mu;
// 			fx_vis+=        dhdx * dudx * mu;
			
// 			// ss22
// 			// 1
// 			ph = 0.5*(	+phit[jj-1][ii  ]
// 						+phit[jj  ][ii  ]);
// 			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
// 			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
// 			// vely   =  vv->yy[jj-1][ii  ];
// 			ry = + ((double)ii - 1.5)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0)-yyy->xx[kk];
// 			dvdy   = (uu->yy[jj  ][ii  ] - uu->yy[jj-1][ii  ])*para.idy;
// 			dhdy   = (-lv[jj-1][ii  ] +  lv[jj  ][ii  ])*para.idy;
// 			tq_vis+= ry * dhdy * dvdy * mu;	
// 			fy_vis+=        dhdy * dvdy * mu;	
// 			// 2
// 			ph = 0.5*(	+phit[jj  ][ii  ]
// 						+phit[jj+1][ii  ]);
// 			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
// 			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
// 			// vely   =  vv->yy[jj  ][ii  ];
// 			ry = + ((double)ii - 1.5)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0)-yyy->xx[kk];
// 			dvdy   = (uu->yy[jj  ][ii  ] - uu->yy[jj-1][ii  ])*para.idy;
// 			dhdy   = (-lv[jj  ][ii  ] +  lv[jj+1][ii  ])*para.idy; 
// 			tq_vis+= ry * dhdy * dvdy * mu;
// 			fy_vis+=        dhdy * dvdy * mu;		
			
// 			// ss12
// 			// 1
// 			ph = 0.25*(	+phit[jj-1][ii-1]
// 						+phit[jj-1][ii  ]
// 						+phit[jj  ][ii-1]
// 						+phit[jj  ][ii  ]);
// 			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
// 			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
// 			// velx   = ( vv->xx[jj-1][ii-1] + vv->xx[jj  ][ii-1])*0.5;
// 			rx     = -((double)jj - 2.0)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0)-yyy->yy[kk];
// 			dudy   = (-uu->xx[jj-1][ii-1] + uu->xx[jj  ][ii-1])*para.idy;
// 			dvdx   = (-uu->yy[jj-1][ii-1] + uu->yy[jj-1][ii  ])*para.idx;
// 			dhdy   = ( -lv[jj-1][ii  ] +  lv[jj  ][ii  ])*para.idy;
// 			tq_vis+= rx * dhdy * (dudy + dvdx) * mu * 0.25;
// 			fx_vis+=        dhdy * (dudy + dvdx) * mu * 0.25;
// 			// 2
// 			ph = 0.25*(	+phit[jj-1][ii  ]
// 						+phit[jj-1][ii+1]
// 						+phit[jj  ][ii  ]
// 						+phit[jj  ][ii+1]);
// 			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
// 			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
// 			// velx   = ( vv->xx[jj-1][ii  ] + vv->xx[jj  ][ii  ])*0.5;
// 			rx     = - ((double)jj - 2.0)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0)-yyy->yy[kk];
// 			dudy   = (-uu->xx[jj-1][ii  ] + uu->xx[jj  ][ii  ])*para.idy;
// 			dvdx   = (-uu->yy[jj-1][ii  ] + uu->yy[jj-1][ii+1])*para.idx;
// 			dhdy   = ( -lv[jj-1][ii  ] +  lv[jj  ][ii  ])*para.idy;
// 			tq_vis+= rx * dhdy * (dudy + dvdx) * mu * 0.25;
// 			fx_vis+=        dhdy * (dudy + dvdx) * mu * 0.25;
// 			// 3
// 			ph = 0.25*(	+phit[jj  ][ii-1]
// 						+phit[jj  ][ii  ]
// 						+phit[jj+1][ii-1]
// 						+phit[jj+1][ii  ]);
// 			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
// 			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
// 			// velx   = ( vv->xx[jj  ][ii-1] + vv->xx[jj+1][ii-1])*0.5;
// 			rx     = - ((double)jj - 1.0)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0)-yyy->yy[kk];
// 			dudy   = (-uu->xx[jj  ][ii-1] + uu->xx[jj+1][ii-1])*para.idy;
// 			dvdx   = (-uu->yy[jj  ][ii-1] + uu->yy[jj  ][ii  ])*para.idx;
// 			dhdy   = ( -lv[jj  ][ii  ] +  lv[jj+1][ii  ])*para.idy;
// 			tq_vis+= rx * dhdy * (dudy + dvdx) * mu * 0.25;
// 			fx_vis+=        dhdy * (dudy + dvdx) * mu * 0.25;
// 			// 4
// 			ph = 0.25*(	+phit[jj  ][ii  ]
// 						+phit[jj  ][ii+1]
// 						+phit[jj+1][ii  ]
// 						+phit[jj+1][ii+1]);
// 			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
// 			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
// 			// velx   = ( vv->xx[jj  ][ii  ] + vv->xx[jj+1][ii  ])*0.5;
// 			rx     = - ((double)jj - 1.0)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0)-yyy->yy[kk];
// 			dudy   = (-uu->xx[jj  ][ii  ] + uu->xx[jj+1][ii  ])*para.idy;
// 			dvdx   = (-uu->yy[jj  ][ii  ] + uu->yy[jj  ][ii+1])*para.idx;
// 			dhdy   = ( -lv[jj  ][ii  ] +  lv[jj+1][ii  ])*para.idy;
// 			tq_vis+= rx * dhdy * (dudy + dvdx) * mu * 0.25;
// 			fx_vis+=        dhdy * (dudy + dvdx) * mu * 0.25;
			
// 			// ss21
// 			// 1
// 			ph = 0.25*(	+phit[jj-1][ii-1]
// 						+phit[jj-1][ii  ]
// 						+phit[jj  ][ii-1]
// 						+phit[jj  ][ii  ]);
// 			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
// 			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
// 			// vely   = ( vv->yy[jj-1][ii-1] + vv->yy[jj-1][ii  ])*0.5;
// 			ry = + ((double)ii - 2.0)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0)-yyy->xx[kk];
// 			dudy   = (-uu->xx[jj-1][ii-1] + uu->xx[jj  ][ii-1])*para.idy;
// 			dvdx   = (-uu->yy[jj-1][ii-1] + uu->yy[jj-1][ii  ])*para.idx;
// 			dhdx   = ( -lv[jj  ][ii-1] +  lv[jj  ][ii  ])*para.idx;
// 			tq_vis+= ry * dhdx * (dudy + dvdx) * mu * 0.25;
// 			fy_vis+=        dhdx * (dudy + dvdx) * mu * 0.25;
// 			// 2
// 			ph = 0.25*(	+phit[jj-1][ii  ]
// 						+phit[jj-1][ii+1]
// 						+phit[jj  ][ii  ]
// 						+phit[jj  ][ii+1]);
// 			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
// 			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
// 			vely   = ( vv->yy[jj-1][ii  ] + vv->yy[jj-1][ii+1])*0.5;
// 			ry = + ((double)ii - 1.0)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0)-yyy->xx[kk];
// 			dudy   = (-uu->xx[jj-1][ii  ] + uu->xx[jj  ][ii  ])*para.idy;
// 			dvdx   = (-uu->yy[jj-1][ii  ] + uu->yy[jj-1][ii+1])*para.idx;
// 			dhdx   = ( -lv[jj  ][ii  ] +  lv[jj  ][ii+1])*para.idx;
// 			tq_vis+= ry * dhdx * (dudy + dvdx) * mu * 0.25;
// 			fy_vis+=        dhdx * (dudy + dvdx) * mu * 0.25;
// 			// 3
// 			ph = 0.25*(	+phit[jj  ][ii-1]
// 						+phit[jj  ][ii  ]
// 						+phit[jj+1][ii-1]
// 						+phit[jj+1][ii  ]);
// 			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
// 			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
// 			// vely   = ( vv->yy[jj  ][ii-1] + vv->yy[jj  ][ii  ])*0.5;
// 			ry = + ((double)ii - 2.0)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0)-yyy->xx[kk];
// 			dudy   = (-uu->xx[jj  ][ii-1] + uu->xx[jj+1][ii-1])*para.idy;
// 			dvdx   = (-uu->yy[jj  ][ii-1] + uu->yy[jj  ][ii  ])*para.idx;
// 			dhdx   = ( -lv[jj  ][ii-1] +  lv[jj  ][ii  ])*para.idx;
// 			tq_vis+= ry * dhdx * (dudy + dvdx) * mu * 0.25;
// 			fy_vis+=        dhdx * (dudy + dvdx) * mu * 0.25;
// 			// 4
// 			ph = 0.25*(	+phit[jj  ][ii  ]
// 						+phit[jj  ][ii+1]
// 						+phit[jj+1][ii  ]
// 						+phit[jj+1][ii+1]);
// 			ph = MAX(MIN(ph,1.0-1.0e-9),1.0e-9);
// 			mu = mu1 / (1.0 + ph*(mu1/mu2-1.0));
			
// 			// vely   = ( vv->yy[jj  ][ii  ] + vv->yy[jj  ][ii+1])*0.5;
// 			ry = + ((double)ii - 1.0)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0)-yyy->xx[kk];
// 			dudy   = (-uu->xx[jj  ][ii  ] + uu->xx[jj+1][ii  ])*para.idy;
// 			dvdx   = (-uu->yy[jj  ][ii  ] + uu->yy[jj  ][ii+1])*para.idx;
// 			dhdx   = ( -lv[jj  ][ii  ] +  lv[jj  ][ii+1])*para.idx;
// 			tq_vis+= ry * dhdx * (dudy + dvdx) * mu * 0.25;
// 			fy_vis+=      dhdx * (dudy + dvdx) * mu * 0.25;
			
				   
// 			atqp += tq_prs*(para.dx*para.dy) * dl[jj][ii];
// 			afxp += fx_prs*(para.dx*para.dy) * dl[jj][ii];
// 			afyp += fy_prs*(para.dx*para.dy) * dl[jj][ii];

// 			atqv += tq_vis*(para.dx*para.dy) * dl[jj][ii];
// 			afxv += fx_vis*(para.dx*para.dy) * dl[jj][ii];
// 			afyv += fy_vis*(para.dx*para.dy) * dl[jj][ii];

// 			fx_prs+= -        dhdx * pp[jj][ii] * para.ro1 * 0.5;






// 			pp_sum+=pp[jj][ii];
// 			dlt_sum+=dl[jj][ii];
// 			lv_sum+=lv[jj][ii];
// 			dhdx   = (-lv[jj  ][ii-1] + lv[jj  ][ii  ])*para.idx;			
// 			dhdx_sum+=dhdx;
// 			dhdx_dlt_sum+=dhdx*dl[jj][ii]*(para.dx*para.dy)* para.ro1 * 0.5;
// 			dhdx   = (-lv[jj  ][ii  ] + lv[jj  ][ii+1])*para.idx;
// 			dhdx_sum+=dhdx;
// 			dhdx_dlt_sum+=dhdx*dl[jj][ii]*(para.dx*para.dy)* para.ro1 * 0.5;
// 			dhdy   = (-lv[jj-1][ii  ] + lv[jj  ][ii  ])*para.idy;
// 			dhdy_sum+=dhdy;
// 			dhdy_dlt_sum+=dhdy*dl[jj][ii]*(para.dx*para.dy)* para.ro1 * 0.5;
// 			dhdy   = (-lv[jj  ][ii  ] + lv[jj+1][ii  ])*para.idy; 
// 			dhdy_sum+=dhdy;
// 			dhdy_dlt_sum+=dhdy*dl[jj][ii]*(para.dx*para.dy)* para.ro1 * 0.5;
// 			// printf("pp_sum: %3.3e, dlt_sum:%3.3e, lv_sum:%3.3e, \n", pp_sum, dlt_sum, lv_sum);
// 			// printf("dhdx_sum: %3.3e, dhdx_dlt_sum:%3.3e,        \n", dhdx_sum, dhdx_dlt_sum);
// 			// printf("dhdy_sum: %3.3e, dhdy_dlt_sum:%3.3e,        \n\n", dhdy_sum, dhdy_dlt_sum);

// 			if(dl[jj][ii]<0.9 &&dl[jj][ii]>0.1 ){
// 				pp_sum_if+=pp[jj][ii]*(para.dx*para.dy);
// 				dlt_sum_if+=dl[jj][ii]*(para.dx*para.dy);
// 				lv_sum_if+=lv[jj][ii]*(para.dx*para.dy);
// 				dhdx   = (-lv[jj  ][ii-1] + lv[jj  ][ii  ])*para.idx;
// 				dhdx_sum_if+=dhdx*(para.dx*para.dy);
// 				dhdx_dlt_sum_if+=dhdx*dl[jj][ii]*(para.dx*para.dy)* para.ro1 * 0.5;
// 				dhdx   = (-lv[jj  ][ii  ] + lv[jj  ][ii+1])*para.idx;
// 				dhdx_sum_if+=dhdx*(para.dx*para.dy);
// 				dhdx_dlt_sum_if+=dhdx*dl[jj][ii]*(para.dx*para.dy)* para.ro1 * 0.5;
// 				dhdy   = (-lv[jj-1][ii  ] + lv[jj  ][ii  ])*para.idy;
// 				dhdy_sum_if+=dhdy*(para.dx*para.dy);
// 				dhdy_dlt_sum_if+=dhdy*dl[jj][ii]*(para.dx*para.dy)* para.ro1 * 0.5;
// 				dhdy   = (-lv[jj  ][ii  ] + lv[jj+1][ii  ])*para.idy; 
// 				dhdy_sum_if+=dhdy*(para.dx*para.dy);
// 				dhdy_dlt_sum_if+=dhdy*dl[jj][ii]*(para.dx*para.dy)* para.ro1 * 0.5;
// 				// printf("pp_sum_if: %3.3e, dlt_sum_if:%3.3e, lv_sum_if:%3.3e, \n", pp_sum_if, dlt_sum_if, lv_sum_if);
// 				// printf("dhdx_sum_if: %3.3e, dhdx_dlt_sum_if:%3.3e,        \n", dhdx_sum_if, dhdx_dlt_sum_if);
// 				// printf("dhdy_sum_if: %3.3e, dhdy_dlt_sum_if:%3.3e,        \n\n", dhdy_sum_if, dhdy_dlt_sum_if);
// 			}

			
			
// 			// if(dl[jj][ii]<0.9 &&dl[jj][ii]>0.1 ){
// 			// 	printf("ii: %d, jj:%d, dlt:%3.3e, \n", ii, jj, dl[jj][ii]);
// 			// 	printf("tq_prs:%3.9e, fx_prs:%3.9e,fy_prs:%3.9e\n", tq_prs, fx_prs, fy_prs);
// 			// 	printf("  atqp:%3.9e ,  afxp:%3.9e,  afyp:%3.9e\n", atqp, afxp, afyp);
// 			// 	printf("  atqv:%3.9e ,  afxv:%3.9e,  afyv:%3.9e\n\n\n", atqv, afxv, afyv);
// 			// }
						
			
// 		}
// 	}


		
// 	// fsf->xx[kk] = afxp+afxv;
// 	// fsf->yy[kk] = afyp+afyv;
// 	// fsm[kk]    = atqp+atqv;

// 	fsf->xx[kk] = -afxp-afxv;
// 	fsf->yy[kk] = -afyp-afyv;
// 	fsm[kk]     = -atqp-atqv;

// 	// printf("pp_sum: %3.3e, dlt_sum:%3.3e, lv_sum:%3.3e, \n", pp_sum, dlt_sum, lv_sum);
// 	// printf("dhdx_sum: %3.3e, dhdx_dlt_sum:%3.3e,        \n", dhdx_sum, dhdx_dlt_sum);
// 	// printf("dhdy_sum: %3.3e, dhdy_dlt_sum:%3.3e,        \n", dhdy_sum, dhdy_dlt_sum);	
// 	// printf("pp_sum_if: %3.3e, dlt_sum_if:%3.3e, lv_sum_if:%3.3e, \n", pp_sum_if, dlt_sum_if, lv_sum_if);
// 	// printf("dhdx_sum_if: %3.3e, dhdx_dlt_sum_if:%3.3e,        \n", dhdx_sum_if, dhdx_dlt_sum_if);
// 	// printf("dhdy_sum_if: %3.3e, dhdy_dlt_sum_if:%3.3e,        \n", dhdy_sum_if, dhdy_dlt_sum_if);
// 	// printf("tq_prs:%3.9e, fx_prs:%3.9e,fy_prs:%3.9e\n", tq_prs, fx_prs, fy_prs);
// 	// printf("  atqp:%3.9e ,  afxp:%3.9e,  afyp:%3.9e\n", atqp, afxp, afyp);
// 	// printf("  atqv:%3.9e ,  afxv:%3.9e,  afyv:%3.9e\n", atqv, afxv, afyv);	
// 	// printf("  fm3[0]: %3.9f, ff3->xx[0]:%3.9f ,  ff3->yy[0]:%3.9f,\n calc_fp_finish\n\n\n\n", fsm[0] , fsf->xx[0], fsf->yy[0]);	


// }
// }



