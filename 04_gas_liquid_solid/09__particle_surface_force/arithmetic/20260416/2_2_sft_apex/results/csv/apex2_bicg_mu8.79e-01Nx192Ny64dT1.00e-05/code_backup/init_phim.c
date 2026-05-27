void init_phim(double **phi, coord1 *yyy)
{
	int ii, jj;
	int ni, nj;
	int ti, tj;
	int ex, ey;
	double dis_xm, dis_xp;
	double dis_ym, dis_yp;
	double rr_mm, rr_mp, rr_pm, rr_pp;
	double rr_ti, rr_tj;
	double vol, dvol;
	double radi;
	double radi_x, radi_y;
	
	
	ex = para.nx+4;
	ey = para.ny+4;
	
	
	ni = nj = 16;
	dvol = 1.0/(double)(ni*nj);
	radi = 0.5*para.Dp;
	radi_x = 0.5*para.Dp;
	radi_y = 0.5*para.Dp;

	
	// CIRCLE
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj, ti, tj) \
	private(dis_xm, dis_xp, dis_ym, dis_yp) \
	private(rr_mm, rr_mp, rr_pm, rr_pp, rr_ti, rr_tj) \
	private(vol) \
	shared(ex, ey, para, radi, dvol, ni, nj, phi,yyy)
	#endif
	for(jj=0; jj<ey; jj++){
	for(ii=0; ii<ex; ii++){
		phi[jj][ii] = 1.0e-9;
		vol = 0.0;
		// // @ cell centre
		dis_xm = ((double)ii - 2.0)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0)- yyy->xx[0];
		dis_xp = ((double)ii - 1.0)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0)- yyy->xx[0];
		dis_ym = ((double)jj - 2.0)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0)- yyy->yy[0];
		dis_yp = ((double)jj - 1.0)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0)- yyy->yy[0];
		rr_mm = sqrt(pow(dis_ym, 2.0) + pow(dis_xm, 2.0));
		rr_mp = sqrt(pow(dis_ym, 2.0) + pow(dis_xp, 2.0));
		rr_pm = sqrt(pow(dis_yp, 2.0) + pow(dis_xm, 2.0));
		rr_pp = sqrt(pow(dis_yp, 2.0) + pow(dis_xp, 2.0));
		vol = 0.0;
		if(rr_mm < radi
		&& rr_mp < radi
		&& rr_pm < radi
		&& rr_pp < radi){						
			vol = 1.0;
		}
		else if(
		   rr_mm < radi
		|| rr_mp < radi
		|| rr_pm < radi
		|| rr_pp < radi){
			for(tj = 0; tj < nj; tj++){
			for(ti = 0; ti < ni; ti++){
				rr_ti = para.dx/(double)ni*((double)ti+0.5) + dis_xm;
				rr_tj = para.dy/(double)nj*((double)tj+0.5) + dis_ym;
				if(sqrt(pow(rr_tj, 2.0) + pow(rr_ti, 2.0)) < radi){
						vol += dvol;
				}
			}
			}
		}
		phi[jj][ii] = MAX(MIN(    vol,1.0-1.0e-9),1.0e-9);
	}
	}




	// // SQUARE
	// #ifdef _OPENMP
	// #pragma omp parallel for \
	// default(none) \
	// private(ii, jj, ti, tj) \
	// private(dis_xm, dis_xp, dis_ym, dis_yp) \
	// private(rr_mm, rr_mp, rr_pm, rr_pp, rr_ti, rr_tj) \
	// private(vol) \
	// shared(ex, ey, para, radi, radi_x, radi_y, dvol, ni, nj, phi, yyy)
	// #endif
	// for(jj=0; jj<ey; jj++){
	// for(ii=0; ii<ex; ii++){
		
	// 	phi[jj][ii] = 1.0e-9;
		
		
	// 	// @ cell centre
	// 	dis_xm = ((double)ii - 2.0)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0) - yyy->xx[0];
	// 	dis_xp = ((double)ii - 1.0)*para.dx - 0.5*para.lx*para.nx/(double)(para.nx-0) - yyy->xx[0];
	// 	dis_ym = ((double)jj - 2.0)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0) - yyy->yy[0];
	// 	dis_yp = ((double)jj - 1.0)*para.dy - 0.5*para.ly*para.ny/(double)(para.ny-0) - yyy->yy[0];
		
	// 	rr_mm = sqrt(pow(dis_ym, 2.0) + pow(dis_xm, 2.0));
	// 	rr_mp = sqrt(pow(dis_ym, 2.0) + pow(dis_xp, 2.0));
	// 	rr_pm = sqrt(pow(dis_yp, 2.0) + pow(dis_xm, 2.0));
	// 	rr_pp = sqrt(pow(dis_yp, 2.0) + pow(dis_xp, 2.0));
	// 	vol = 0.0;
	// 	if(fabs(dis_xm) < radi_x
	// 	&& fabs(dis_xp) < radi_x
	// 	&& fabs(dis_ym) < radi_y
	// 	&& fabs(dis_yp) < radi_y){						
	// 		vol = 1.0;
	// 	}
	// 	else if(fabs(dis_xm) < radi_x
	// 		 || fabs(dis_xp) < radi_x
	// 		 || fabs(dis_ym) < radi_y
	// 		 || fabs(dis_yp) < radi_y){
	// 		for(tj = 0; tj < nj; tj++){
	// 		for(ti = 0; ti < ni; ti++){
	// 			rr_ti = para.dx/(double)ni*((double)ti+0.5) + dis_xm;
	// 			rr_tj = para.dy/(double)nj*((double)tj+0.5) + dis_ym;
	// 			if(fabs(rr_ti) < radi_x && fabs(rr_tj) < radi_y){
	// 					vol += dvol;
	// 			}
	// 		}
	// 		}
	// 	}
	// 	phi[jj][ii] = MAX(MIN(    vol,1.0-1.0e-9),1.0e-9);		
	// }
	// }
	













}

