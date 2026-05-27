// double calc_vol(
	// int kk, dem_fnc *dem, 
	// double dis_xm, double dis_xp, double dis_ym, double dis_yp, 
	// double  rr_mm, double  rr_mp, double  rr_pm, double  rr_pp, 
	// double  pp_xm, double  pp_xp, double  pp_ym, double  pp_yp, 
	// double tht, double vol)
// {
	
	// if(rr_mm < 0.5*dem[kk].dd
	// && rr_mp < 0.5*dem[kk].dd
	// && rr_pm < 0.5*dem[kk].dd
	// && rr_pp < 0.5*dem[kk].dd){						
		// vol = 1.0;
	// }
	// else if(rr_mm>= 0.5*dem[kk].dd
		 // && rr_mp < 0.5*dem[kk].dd
		 // && rr_pm < 0.5*dem[kk].dd
		 // && rr_pp < 0.5*dem[kk].dd){
			// pp_ym = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xm, 2.0));
			// pp_xm = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_ym, 2.0));
			// tht   = fabs(atan2(pp_ym, dis_xm)-atan2(dis_ym, pp_xm));
			// tht   = MIN(tht, 2.0*pi-tht);
			// vol = 1.0
				// - 0.5*fabs(dis_xm-pp_xm)*para.idx
					 // *fabs(dis_ym-pp_ym)*para.idy
				// - 0.5*fabs(dis_xm*dis_ym - pp_xm*pp_ym)*para.idx*para.idy
				// +0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
	// }
	// else if(rr_mm < 0.5*dem[kk].dd
		 // && rr_mp>= 0.5*dem[kk].dd
		 // && rr_pm < 0.5*dem[kk].dd
		 // && rr_pp < 0.5*dem[kk].dd){
			// pp_yp = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xp, 2.0));
			// pp_xm = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_ym, 2.0));
			// tht   = fabs(atan2(pp_yp, dis_xp)-atan2(dis_ym, pp_xm));
			// tht   = MIN(tht, 2.0*pi-tht);
			// vol = 1.0
				// - 0.5*fabs(dis_xp-pp_xm)*para.idx
					 // *fabs(dis_ym-pp_yp)*para.idy
				// - 0.5*fabs(dis_xp*dis_ym - pp_xm*pp_yp)*para.idx*para.idy
				// +0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
	// }
	// else if(rr_mm < 0.5*dem[kk].dd
		 // && rr_mp < 0.5*dem[kk].dd
		 // && rr_pm>= 0.5*dem[kk].dd
		 // && rr_pp < 0.5*dem[kk].dd){
			// pp_ym = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xm, 2.0));
			// pp_xp = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_yp, 2.0));
			// tht   = fabs(atan2(pp_ym, dis_xm)-atan2(dis_yp, pp_xp));
			// tht   = MIN(tht, 2.0*pi-tht);
			// vol = 1.0
				// - 0.5*fabs(dis_xm-pp_xp)*para.idx
					 // *fabs(dis_yp-pp_ym)*para.idy
				// - 0.5*fabs(dis_xm*dis_yp - pp_xp*pp_ym)*para.idx*para.idy
				// +0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
	// }
	// else if(rr_mm < 0.5*dem[kk].dd
		 // && rr_mp < 0.5*dem[kk].dd
		 // && rr_pm < 0.5*dem[kk].dd
		 // && rr_pp>= 0.5*dem[kk].dd){
			// pp_yp = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xp, 2.0));
			// pp_xp = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_yp, 2.0));
			// tht   = fabs(atan2(pp_yp, dis_xp)-atan2(dis_yp, pp_xp));
			// tht   = MIN(tht, 2.0*pi-tht);
			// vol = 1.0
				// - 0.5*fabs(dis_xp-pp_xp)*para.idx
					 // *fabs(dis_yp-pp_yp)*para.idy
				// - 0.5*fabs(dis_xp*dis_yp - pp_xp*pp_yp)*para.idx*para.idy
				// +0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
		
		// // printf("t = %lf   v = %lf\n",tht,vol);
	// }
	// else if(rr_mm>= 0.5*dem[kk].dd
		 // && rr_mp>= 0.5*dem[kk].dd
		 // && rr_pm>= 0.5*dem[kk].dd
		 // && rr_pp < 0.5*dem[kk].dd){
			// pp_yp = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xp, 2.0));
			// pp_xp = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_yp, 2.0));
			// tht   = fabs(atan2(pp_yp, dis_xp)-atan2(dis_yp, pp_xp));
			// tht   = MIN(tht, 2.0*pi-tht);
			// vol = 0.5*fabs(dis_xp-pp_xp)*para.idx
					 // *fabs(dis_yp-pp_yp)*para.idy
				// - 0.5*fabs(dis_xp*dis_yp - pp_xp*pp_yp)*para.idx*para.idy
				// +0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
	// }
	// else if(rr_mm>= 0.5*dem[kk].dd
		 // && rr_mp>= 0.5*dem[kk].dd
		 // && rr_pm < 0.5*dem[kk].dd
		 // && rr_pp>= 0.5*dem[kk].dd){
			// pp_ym = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xm, 2.0));
			// pp_xp = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_yp, 2.0));
			// tht   = fabs(atan2(pp_ym, dis_xm)-atan2(dis_yp, pp_xp));
			// tht   = MIN(tht, 2.0*pi-tht);
			// vol = 0.5*fabs(dis_xm-pp_xp)*para.idx
					 // *fabs(dis_yp-pp_ym)*para.idy
				// - 0.5*fabs(dis_xm*dis_yp - pp_xp*pp_ym)*para.idx*para.idy
				// +0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
	// }
	// else if(rr_mm>= 0.5*dem[kk].dd
		 // && rr_mp < 0.5*dem[kk].dd
		 // && rr_pm>= 0.5*dem[kk].dd
		 // && rr_pp>= 0.5*dem[kk].dd){
			// pp_yp = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xp, 2.0));
			// pp_xm = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_ym, 2.0));
			// tht   = fabs(atan2(pp_yp, dis_xp)-atan2(dis_ym, pp_xm));
			// tht   = MIN(tht, 2.0*pi-tht);
			// vol = 0.5*fabs(dis_xp-pp_xm)*para.idx
					 // *fabs(dis_ym-pp_yp)*para.idy
				// - 0.5*fabs(dis_xp*dis_ym - pp_xm*pp_yp)*para.idx*para.idy
				// +0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
	// }
	// else if(rr_mm < 0.5*dem[kk].dd
		 // && rr_mp>= 0.5*dem[kk].dd
		 // && rr_pm>= 0.5*dem[kk].dd
		 // && rr_pp>= 0.5*dem[kk].dd){
			// pp_ym = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xm, 2.0));
			// pp_xm = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_ym, 2.0));
			// tht   = fabs(atan2(pp_ym, dis_xm)-atan2(dis_ym, pp_xm));
			// tht   = MIN(tht, 2.0*pi-tht);
			// vol = 0.5*fabs(dis_xm-pp_xm)*para.idx
					 // *fabs(dis_ym-pp_ym)*para.idy
				// - 0.5*fabs(dis_xm*dis_ym - pp_xm*pp_ym)*para.idx*para.idy
				// +0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
		
		// // printf("t = %lf   v = %lf\n",tht,vol);
	// }
	// else if(rr_mm>= 0.5*dem[kk].dd
		 // && rr_mp>= 0.5*dem[kk].dd
		 // && rr_pm < 0.5*dem[kk].dd
		 // && rr_pp < 0.5*dem[kk].dd){
			// pp_yp = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xp, 2.0));
			// pp_ym = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xm, 2.0));
			// tht   = fabs(atan2(pp_ym, dis_xm)-atan2(pp_yp, dis_xp));
			// tht   = MIN(tht, 2.0*pi-tht);
			// vol = 0.5*fabs(pp_yp + pp_ym - 2.0*dis_yp)*para.idy
				// - 0.5*fabs(dis_xp*pp_ym - dis_xm*pp_yp)*para.idx*para.idy
				// +0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
	// }
	// else if(rr_mm < 0.5*dem[kk].dd
		 // && rr_mp < 0.5*dem[kk].dd
		 // && rr_pm>= 0.5*dem[kk].dd
		 // && rr_pp>= 0.5*dem[kk].dd){
			// pp_yp = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xp, 2.0));
			// pp_ym = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xm, 2.0));
			// tht   = fabs(atan2(pp_ym, dis_xm)-atan2(pp_yp, dis_xp));
			// tht   = MIN(tht, 2.0*pi-tht);
			// vol = 0.5*fabs(pp_yp + pp_ym - 2.0*dis_ym)*para.idy
				// - 0.5*fabs(dis_xp*pp_ym - dis_xm*pp_yp)*para.idx*para.idy
				// +0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
	// }
	// else if(rr_mm>= 0.5*dem[kk].dd
		 // && rr_mp < 0.5*dem[kk].dd
		 // && rr_pm>= 0.5*dem[kk].dd
		 // && rr_pp < 0.5*dem[kk].dd){
			// pp_xp = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_yp, 2.0));
			// pp_xm = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_ym, 2.0));
			// tht   = fabs(atan2(dis_yp, pp_xp)-atan2(dis_ym, pp_xm));
			// tht   = MIN(tht, 2.0*pi-tht);
			// vol = 0.5*fabs(pp_xp + pp_xm - 2.0*dis_xp)*para.idy
				// - 0.5*fabs(pp_xp*dis_ym - pp_xm*dis_yp)*para.idx*para.idy
				// +0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
	// }
	// else if(rr_mm < 0.5*dem[kk].dd
		 // && rr_mp>= 0.5*dem[kk].dd
		 // && rr_pm < 0.5*dem[kk].dd
		 // && rr_pp>= 0.5*dem[kk].dd){
			// pp_xp = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_yp, 2.0));
			// pp_xm = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_ym, 2.0));
			// tht   = fabs(atan2(dis_yp, pp_xp)-atan2(dis_ym, pp_xm));
			// tht   = MIN(tht, 2.0*pi-tht);
			// vol = 0.5*fabs(pp_xp + pp_xm - 2.0*dis_xm)*para.idy
				// - 0.5*fabs(pp_xp*dis_ym - pp_xm*dis_yp)*para.idx*para.idy
				// +0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
		
		// // printf("t = %lf   v = %lf\n",tht,vol);
	// }
	
	// return(vol);
// }

extern void initial_ta(double ***, coord ***);
extern void boundary_ta(int, int, int, double ***, coord ***);

void ptcl_frc(
	dem_fnc *dem, 
	coord   *yyy, coord  *vvv, double *omg, 
	coord   *fsf, double *fsm, 
	double **smooth,
	double **aaa, coord **aax, 
	double ***taa, coord ***tax, 
	double ***saa, coord ***sax, 
	coord **vvx, coord **uu3, double **ppp)
{	
	// double pi = 4.0*atan(1.0);
	
	int ii, jj;
	int para_ny_4 = para.ny+4;
	int para_nx_4 = para.nx+4;
	int para_ny_2 = para.ny+2;
	int para_nx_2 = para.nx+2;
	int kk;
	
	int ti, tj;
	double dis_xm, dis_ym;
	double dis_xp, dis_yp;
	double rr_mm, rr_mp, rr_pm, rr_pp;
	double rr_ti, rr_tj, rr, rd;
	double vx, vy, fx, fy;
	double vol, dvol;
	double tt_fx, tt_fy, tt_fm;
	double pp_xm, pp_xp, pp_ym, pp_yp, tht;
	double ss_11, ss_12;
	double ss_21, ss_22;
	double dhdx,  dhdy;
	
	
	
	vol   = 0.0;
	tt_fx = 0.0;
	tt_fy = 0.0;
	
	initial_ta(taa, tax);
	initial_ta(saa, sax);
	
	
	#ifdef _OPENMP
	#pragma omp parallel for simd \
	default(none) \
	private(ii, jj, kk) \
	private(dis_xm, dis_xp, dis_ym, dis_yp) \
	private(rr_mm, rr_mp, rr_pm, rr_pp) \
	private(vol) \
	private(rr_ti, rr_tj, rr, rd) \
	private(pp_xm, pp_xp, pp_ym, pp_yp, tht) \
	shared(para, para_nx_4, para_ny_4) \
	shared(yyy, dem, taa, tax)
	#endif
	for(jj = 0; jj < para_ny_4; jj++)
	for(ii = 0; ii < para_nx_4; ii++){
		for(kk=0; kk<para.np; kk++){
				
			rr_ti = ((double)ii - 1.5)*para.dx - yyy[kk].xx;
			rr_tj = ((double)jj - 1.5)*para.dy - yyy[kk].yy;
			rr    = sqrt(pow(rr_ti, 2.0) + pow(rr_tj, 2.0));
			rd    = 0.5*dem[kk].dd + 3.0*sqrt(pow(para.dx,2.0)+pow(para.dy,2.0));
			if(rr < rd){
				
				// @ cell centre
				dis_xm = ((double)ii - 2.0)*para.dx - yyy[kk].xx;
				dis_xp = ((double)ii - 1.0)*para.dx - yyy[kk].xx;
				dis_ym = ((double)jj - 2.0)*para.dy - yyy[kk].yy;
				dis_yp = ((double)jj - 1.0)*para.dy - yyy[kk].yy;
				
				rr_mm = sqrt(pow(dis_ym, 2.0) + pow(dis_xm, 2.0));
				rr_mp = sqrt(pow(dis_ym, 2.0) + pow(dis_xp, 2.0));
				rr_pm = sqrt(pow(dis_yp, 2.0) + pow(dis_xm, 2.0));
				rr_pp = sqrt(pow(dis_yp, 2.0) + pow(dis_xp, 2.0));
				
				pp_xm = 0.0; pp_xp = 0.0;
				pp_ym = 0.0; pp_yp = 0.0;
				tht = 0.0; vol = 0.0;
				
				vol = calc_vol(
					kk, dem, 
					dis_xm, dis_xp, dis_ym, dis_yp, 
					rr_mm, rr_mp, rr_pm, rr_pp, 
					pp_xm, pp_xp, pp_ym, pp_yp, 
					tht, vol
					); 
				
				taa[kk][jj][ii] += vol;
				
				
				
				// @ x of eular grid 
				dis_xm = ((double)ii - 1.5)*para.dx - yyy[kk].xx;
				dis_xp = ((double)ii - 0.5)*para.dx - yyy[kk].xx;
				dis_ym = ((double)jj - 2.0)*para.dy - yyy[kk].yy;
				dis_yp = ((double)jj - 1.0)*para.dy - yyy[kk].yy;
				
				rr_mm = sqrt(pow(dis_ym, 2.0) + pow(dis_xm, 2.0));
				rr_mp = sqrt(pow(dis_ym, 2.0) + pow(dis_xp, 2.0));
				rr_pm = sqrt(pow(dis_yp, 2.0) + pow(dis_xm, 2.0));
				rr_pp = sqrt(pow(dis_yp, 2.0) + pow(dis_xp, 2.0));
				
				pp_xm = 0.0; pp_xp = 0.0;
				pp_ym = 0.0; pp_yp = 0.0;
				tht = 0.0; vol = 0.0;
				
				vol = calc_vol(
					kk, dem, 
					dis_xm, dis_xp, dis_ym, dis_yp, 
					rr_mm, rr_mp, rr_pm, rr_pp, 
					pp_xm, pp_xp, pp_ym, pp_yp, 
					tht, vol
					); 
				
				tax[kk][jj][ii].xx += vol;
				
				
				
				// @ y of eular grid 
				dis_xm = ((double)ii - 2.0)*para.dx - yyy[kk].xx;
				dis_xp = ((double)ii - 1.0)*para.dx - yyy[kk].xx;
				dis_ym = ((double)jj - 1.5)*para.dy - yyy[kk].yy;
				dis_yp = ((double)jj - 0.5)*para.dy - yyy[kk].yy;
				
				rr_mm = sqrt(pow(dis_ym, 2.0) + pow(dis_xm, 2.0));
				rr_mp = sqrt(pow(dis_ym, 2.0) + pow(dis_xp, 2.0));
				rr_pm = sqrt(pow(dis_yp, 2.0) + pow(dis_xm, 2.0));
				rr_pp = sqrt(pow(dis_yp, 2.0) + pow(dis_xp, 2.0));
				
				pp_xm = 0.0; pp_xp = 0.0;
				pp_ym = 0.0; pp_yp = 0.0;
				tht = 0.0; vol = 0.0;
				
				vol = calc_vol(
					kk, dem, 
					dis_xm, dis_xp, dis_ym, dis_yp, 
					rr_mm, rr_mp, rr_pm, rr_pp, 
					pp_xm, pp_xp, pp_ym, pp_yp, 
					tht, vol
					); 
				
				tax[kk][jj][ii].yy += vol;
			}
		}
	}
	
	
	#ifdef _OPENMP
	#pragma omp parallel for simd \
	default(none) \
	private(ii, jj, kk) \
	shared(para, fsf, fsm, taa, tax)
	#endif
	for(kk=0; kk<para.np; kk++){
		boundary_ta(ii, jj, kk, taa, tax);
		
		fsf[kk].xx = 0.0;
		fsf[kk].yy = 0.0;
		fsm[kk]    = 0.0;
	}
	
	
	#ifdef _OPENMP
	#pragma omp parallel for simd \
	default(none) \
	private(ii, jj, kk) \
	private(ti, tj) \
	private(vx, vy, fx, fy) \
	private(rr_ti, rr_tj, rr, rd) \
	shared(para, para_nx_2, para_ny_2) \
	shared(yyy, dem, saa, taa, smooth, sax, tax, aaa, vvv, omg, uu3, aax, vvx) \
	reduction(+: vol, tt_fx, tt_fy)
	#endif
	for(jj = 2; jj < para_ny_2; jj++)
	for(ii = 2; ii < para_nx_2; ii++){
		for(kk=0; kk<para.np; kk++){
				
			rr_ti = ((double)ii - 1.5)*para.dx - yyy[kk].xx;
			rr_tj = ((double)jj - 1.5)*para.dy - yyy[kk].yy;
			rr    = sqrt(pow(rr_ti, 2.0) + pow(rr_tj, 2.0));
			rd    = 0.5*dem[kk].dd + 3.0*sqrt(pow(para.dx,2.0)+pow(para.dy,2.0));
			if(rr < rd){
				
				// @ cell centre			
				for(tj = -1; tj <= 1; tj++){
				for(ti = -1; ti <= 1; ti++){
					if(ii + ti >= 0 && ii + ti < para.nx+4
					&& jj + tj >= 0 && jj + tj < para.ny+4){
						saa[kk][jj][ii]
							+= taa[kk][jj + tj][ii + ti]
							   *smooth[tj +  2][ti +  2];
							   
						sax[kk][jj][ii].xx 
						+= tax[kk][jj + tj][ii + ti].xx
						   *smooth[tj +  2][ti +  2];
						   
						sax[kk][jj][ii].yy
						+= tax[kk][jj + tj][ii + ti].yy
						   *smooth[tj +  2][ti +  2];
					}
				}
				}
				
			}
		}
		
		vol = 0.0;
		for(kk=0; kk<para.np; kk++){
			vol += saa[kk][jj][ii];
		}
		aaa[jj][ii] = vol;
		
		vol   = 0.0;
		tt_fx = 0.0;
		for(kk=0; kk<para.np; kk++){
			rr_ti = ((double)ii - 1.0)*para.dx - yyy[kk].xx;
			rr_tj = ((double)jj - 1.5)*para.dy - yyy[kk].yy;
			rr    = sqrt(pow(rr_ti, 2.0) + pow(rr_tj, 2.0));
			vx    = vvv[kk].xx - omg[kk]*rr*sin(atan2(rr_tj, rr_ti));
			fx    = vx-uu3[jj][ii].xx;
			
			vol  +=sax[kk][jj][ii].xx;
			tt_fx+=sax[kk][jj][ii].xx*fx;
		}
		aax[jj][ii].xx = vol;
		vvx[jj][ii].xx = tt_fx;
		
		vol   = 0.0;
		tt_fy = 0.0;
		for(kk=0; kk<para.np; kk++){
			rr_ti = ((double)ii - 1.5)*para.dx - yyy[kk].xx;
			rr_tj = ((double)jj - 1.0)*para.dy - yyy[kk].yy;
			rr    = sqrt(pow(rr_ti, 2.0) + pow(rr_tj, 2.0));
			vy    = vvv[kk].yy + omg[kk]*rr*cos(atan2(rr_tj, rr_ti));
			fy    = vy-uu3[jj][ii].yy;
			
			vol  +=sax[kk][jj][ii].yy;
			tt_fy+=sax[kk][jj][ii].yy*fy;
		}
		aax[jj][ii].yy = vol;
		vvx[jj][ii].yy = tt_fy;
	}
	
	
	#ifdef _OPENMP
	#pragma omp parallel for simd \
	default(none) \
	private(ii, jj, kk) \
	private(rr_ti, rr_tj, rr, rd) \
	private(vx, vy, fx, fy) \
	private(ss_11, ss_12, ss_21, ss_22) \
	private(dhdx, dhdy) \
	shared(para, para_nx_2, para_ny_2) \
	shared(yyy, dem, sax, ppp, uu3, fsf, fsm)
	#endif
	for(jj = 2; jj < para_ny_2; jj++)
	for(ii = 2; ii < para_nx_2; ii++){
		for(kk=0; kk<para.np; kk++){	
				
			rr_ti = ((double)ii - 1.5)*para.dx - yyy[kk].xx;
			rr_tj = ((double)jj - 1.5)*para.dy - yyy[kk].yy;
			rr    = sqrt(pow(rr_ti, 2.0) + pow(rr_tj, 2.0));
			rd    = 0.5*dem[kk].dd + 3.0*sqrt(pow(para.dx,2.0)+pow(para.dy,2.0));
			if(rr < rd){		
			
				dhdx  = sax[kk][jj][ii].xx-sax[kk][jj  ][ii-1].xx; 
				dhdy  = sax[kk][jj][ii].yy-sax[kk][jj-1][ii  ].yy;
				dhdx *= para.idx; 
				dhdy *= para.idy;
				
				
				ss_11 = - ppp[jj  ][ii  ] * para.ro
						+(uu3[jj  ][ii  ].xx-uu3[jj  ][ii-1].xx)*para.idx*para.mu*2.0;
						
				ss_12 = +(uu3    [jj  ][ii-1].xx-uu3    [jj-1][ii-1].xx)*para.idy*para.mu*0.25
						*(sax[kk][jj  ][ii-1].xx-sax[kk][jj-1][ii-1].xx)*para.idy
						+(uu3    [jj  ][ii  ].xx-uu3    [jj-1][ii  ].xx)*para.idy*para.mu*0.25
						*(sax[kk][jj  ][ii  ].xx-sax[kk][jj-1][ii  ].xx)*para.idy
						+(uu3    [jj+1][ii-1].xx-uu3    [jj  ][ii-1].xx)*para.idy*para.mu*0.25
						*(sax[kk][jj+1][ii-1].xx-sax[kk][jj  ][ii-1].xx)*para.idy
						+(uu3    [jj+1][ii  ].xx-uu3    [jj  ][ii  ].xx)*para.idy*para.mu*0.25
						*(sax[kk][jj+1][ii  ].xx-sax[kk][jj  ][ii  ].xx)*para.idy
				
						+(uu3    [jj-1][ii  ].yy-uu3    [jj-1][ii-1].yy)*para.idx*para.mu*0.25
						*(sax[kk][jj  ][ii-1].xx-sax[kk][jj-1][ii-1].xx)*para.idy
						+(uu3    [jj-1][ii+1].yy-uu3    [jj-1][ii  ].yy)*para.idx*para.mu*0.25
						*(sax[kk][jj  ][ii  ].xx-sax[kk][jj-1][ii  ].xx)*para.idy
						+(uu3    [jj  ][ii  ].yy-uu3    [jj  ][ii-1].yy)*para.idx*para.mu*0.25
						*(sax[kk][jj+1][ii-1].xx-sax[kk][jj  ][ii-1].xx)*para.idy
						+(uu3    [jj  ][ii+1].yy-uu3    [jj  ][ii  ].yy)*para.idx*para.mu*0.25
						*(sax[kk][jj+1][ii  ].xx-sax[kk][jj  ][ii  ].xx)*para.idy;
						
				ss_21 = +(uu3    [jj  ][ii-1].xx-uu3    [jj-1][ii-1].xx)*para.idy*para.mu*0.25
						*(sax[kk][jj-1][ii  ].yy-sax[kk][jj-1][ii-1].yy)*para.idx
						+(uu3    [jj  ][ii  ].xx-uu3    [jj-1][ii  ].xx)*para.idy*para.mu*0.25
						*(sax[kk][jj-1][ii+1].yy-sax[kk][jj-1][ii  ].yy)*para.idx
						+(uu3    [jj+1][ii-1].xx-uu3    [jj  ][ii-1].xx)*para.idy*para.mu*0.25
						*(sax[kk][jj  ][ii  ].yy-sax[kk][jj  ][ii-1].yy)*para.idx
						+(uu3    [jj+1][ii  ].xx-uu3    [jj  ][ii  ].xx)*para.idy*para.mu*0.25
						*(sax[kk][jj  ][ii+1].yy-sax[kk][jj  ][ii  ].yy)*para.idx
						
						+(uu3    [jj-1][ii  ].yy-uu3    [jj-1][ii-1].yy)*para.idx*para.mu*0.25
						*(sax[kk][jj-1][ii  ].yy-sax[kk][jj-1][ii-1].yy)*para.idx
						+(uu3    [jj-1][ii+1].yy-uu3    [jj-1][ii  ].yy)*para.idx*para.mu*0.25
						*(sax[kk][jj-1][ii+1].yy-sax[kk][jj-1][ii  ].yy)*para.idx
						+(uu3    [jj  ][ii  ].yy-uu3    [jj  ][ii-1].yy)*para.idx*para.mu*0.25
						*(sax[kk][jj  ][ii  ].yy-sax[kk][jj  ][ii-1].yy)*para.idx
						+(uu3    [jj  ][ii+1].yy-uu3    [jj  ][ii  ].yy)*para.idx*para.mu*0.25
						*(sax[kk][jj  ][ii+1].yy-sax[kk][jj  ][ii  ].yy)*para.idx;
				
				ss_22 = - ppp[jj  ][ii  ] * para.ro
						+(uu3[jj  ][ii  ].yy-uu3[jj-1][ii  ].yy)*para.idy*para.mu*2.0;
				
				
				fx =-dhdx*ss_11
					-     ss_12;
				
				fy =-     ss_21
					-dhdy*ss_22;
				
				fsf[kk].xx += +fx*para.dx*para.dy;
				fsf[kk].yy += +fy*para.dx*para.dy;
				fsm[kk] += +fx*para.dx*para.dy*rr*sin(atan2(rr_tj, rr_ti))
						   -fy*para.dx*para.dy*rr*cos(atan2(rr_tj, rr_ti));
						 
						 
				// vx    = vvv[kk].xx - omg[kk]*rr*sin(atan2(rr_tj, rr_ti));
				// vy    = vvv[kk].yy + omg[kk]*rr*cos(atan2(rr_tj, rr_ti));
				
				// fx    = +vx
						// -0.5*uu3[jj  ][ii-1].xx
						// -0.5*uu3[jj  ][ii  ].xx;
				
				// fy    = +vy
						// -0.5*uu3[jj-1][ii  ].yy
						// -0.5*uu3[jj  ][ii  ].yy;
				
				// fsm[kk] -= (-fx*sin(atan2(rr_tj, rr_ti))+fy*cos(atan2(rr_tj, rr_ti)))
						  // *saa[kk][jj][ii]*rr*para.dx*para.dy*para.ro*para.idT;
					
			}
		}
	}	
	
	
}

