void calc_fp(double **pp, double **dl, double **lv, coord1 *yyy,
			coord1 *ff3,  double *fm3,
			coord1 *pf3,  double *pm3,
			coord1 *vf3,  double *vm3,
			tensor *tau,
			coord  *afp,  double **amp,
			coord  *afv,  double **amv)

{
	int ii, jj;
	int ex, ey;
	double tq_prs, fx_prs, fy_prs;
	double tq_vis, fx_vis, fy_vis;
	double sum_tqp=0.0, sum_fxp=0.0, sum_fyp=0.0;
	double sum_tqv=0.0, sum_fxv=0.0, sum_fyv=0.0;
	double dhdx, dhdy;
	double rx, ry;

	ex = para.nx+2;
	ey = para.ny+2;

	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj, dhdx, dhdy) \
	private(tq_prs, fx_prs, fy_prs, tq_vis, fx_vis, fy_vis) \
	private(rx, ry) \
	shared(ex, ey, para, pp, tau, yyy, dl, lv) \
	shared(pm3, pf3, vm3, vf3, fm3, ff3) \
	shared(afp, amp, afv, amv) \
	reduction(+:sum_tqp, sum_fxp, sum_fyp, sum_tqv, sum_fxv, sum_fyv) 
	#endif
	for(jj=2; jj<ey; jj++){
	for(ii=2; ii<ex; ii++){
		
		tq_prs = 0.0;	fx_prs = 0.0;	fy_prs = 0.0;
		tq_vis = 0.0;	fx_vis = 0.0;	fy_vis = 0.0;
		rx = - ((double)jj - 1.5)*para.dy - 0.5*para.ly-yyy->yy[0];
		ry = + ((double)ii - 1.5)*para.dx - 0.5*para.lx-yyy->xx[0];
		dhdx   = (-lv[jj  ][ii-1] +  lv[jj  ][ii+1])*0.5*para.idx;
		dhdy   = (-lv[jj-1][ii  ] +  lv[jj+1][ii  ])*0.5*para.idy;

		#pragma region pressure_term
		// pp11
		tq_prs+= - rx * dhdx * pp[jj][ii] * para.ro1;
		fx_prs+= -      dhdx * pp[jj][ii] * para.ro1;
		
		// pp22
		tq_prs+= - ry * dhdy * pp[jj][ii] * para.ro1;
		fy_prs+= -      dhdy * pp[jj][ii] * para.ro1;
		#pragma endregion pressure_term

		#pragma region viscous_term
		// ss11	
		tq_vis+= rx * dhdx * tau->xx[jj][ii];
		fx_vis+=      dhdx * tau->xx[jj][ii];
		
		// ss22
		tq_vis+= ry * dhdy * tau->yy[jj][ii];
		fy_vis+=      dhdy * tau->yy[jj][ii];
		
		// ss12
		tq_vis+= rx * dhdy * tau->xy[jj][ii];
		fx_vis+=      dhdy * tau->xy[jj][ii];

		// ss21
		tq_vis+= ry * dhdx * tau->yx[jj][ii];
		fy_vis+=      dhdx * tau->yx[jj][ii];
		#pragma endregion viscous_term

		
		#pragma region accumulation
		amp[jj][ii]     = tq_prs*(para.dx*para.dy) * dl[jj][ii];
		afp->xx[jj][ii] = fx_prs*(para.dx*para.dy) * dl[jj][ii];
		afp->yy[jj][ii] = fy_prs*(para.dx*para.dy) * dl[jj][ii];
		amv[jj][ii]     = tq_vis*(para.dx*para.dy) * dl[jj][ii];
		afv->xx[jj][ii] = fx_vis*(para.dx*para.dy) * dl[jj][ii];
		afv->yy[jj][ii] = fy_vis*(para.dx*para.dy) * dl[jj][ii];


		sum_tqp += amp[jj][ii];
		sum_fxp += afp->xx[jj][ii];
		sum_fyp += afp->yy[jj][ii];
		sum_tqv += amv[jj][ii];
		sum_fxv += afv->xx[jj][ii];
		sum_fyv += afv->yy[jj][ii];
		#pragma endregion accumulation

	}
	}

	pm3[0]     = sum_tqp;
 	pf3->xx[0] = sum_fxp;
	pf3->yy[0] = sum_fyp;

	vm3[0]     = sum_tqv;
 	vf3->xx[0] = sum_fxv;
	vf3->yy[0] = sum_fyv;


	fm3[0]     = pm3[0]     + vm3[0];
 	ff3->xx[0] = pf3->xx[0] + vf3->xx[0];
	ff3->yy[0] = pf3->yy[0] + vf3->yy[0];
}

