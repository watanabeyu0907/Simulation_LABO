double calc_vol(
	int kk, dem_fnc *dem, 
	double dis_xm, double dis_xp, double dis_ym, double dis_yp, 
	double  rr_mm, double  rr_mp, double  rr_pm, double  rr_pp, 
	double  pp_xm, double  pp_xp, double  pp_ym, double  pp_yp, 
	double tht, double vol)
{
	
	if(rr_mm < 0.5*dem[kk].dd
	&& rr_mp < 0.5*dem[kk].dd
	&& rr_pm < 0.5*dem[kk].dd
	&& rr_pp < 0.5*dem[kk].dd){						
		vol = 1.0;
	}
	else if(rr_mm>= 0.5*dem[kk].dd
		 && rr_mp < 0.5*dem[kk].dd
		 && rr_pm < 0.5*dem[kk].dd
		 && rr_pp < 0.5*dem[kk].dd){
			pp_ym = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xm, 2.0));
			pp_xm = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_ym, 2.0));
			tht   = fabs(atan2(pp_ym, dis_xm)-atan2(dis_ym, pp_xm));
			tht   = MIN(tht, 2.0*pi-tht);
			vol = 1.0
				- 0.5*fabs(dis_xm-pp_xm)*para.idx
					 *fabs(dis_ym-pp_ym)*para.idy
				- 0.5*fabs(dis_xm*dis_ym - pp_xm*pp_ym)*para.idx*para.idy
				+0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
	}
	else if(rr_mm < 0.5*dem[kk].dd
		 && rr_mp>= 0.5*dem[kk].dd
		 && rr_pm < 0.5*dem[kk].dd
		 && rr_pp < 0.5*dem[kk].dd){
			pp_yp = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xp, 2.0));
			pp_xm = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_ym, 2.0));
			tht   = fabs(atan2(pp_yp, dis_xp)-atan2(dis_ym, pp_xm));
			tht   = MIN(tht, 2.0*pi-tht);
			vol = 1.0
				- 0.5*fabs(dis_xp-pp_xm)*para.idx
					 *fabs(dis_ym-pp_yp)*para.idy
				- 0.5*fabs(dis_xp*dis_ym - pp_xm*pp_yp)*para.idx*para.idy
				+0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
	}
	else if(rr_mm < 0.5*dem[kk].dd
		 && rr_mp < 0.5*dem[kk].dd
		 && rr_pm>= 0.5*dem[kk].dd
		 && rr_pp < 0.5*dem[kk].dd){
			pp_ym = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xm, 2.0));
			pp_xp = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_yp, 2.0));
			tht   = fabs(atan2(pp_ym, dis_xm)-atan2(dis_yp, pp_xp));
			tht   = MIN(tht, 2.0*pi-tht);
			vol = 1.0
				- 0.5*fabs(dis_xm-pp_xp)*para.idx
					 *fabs(dis_yp-pp_ym)*para.idy
				- 0.5*fabs(dis_xm*dis_yp - pp_xp*pp_ym)*para.idx*para.idy
				+0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
	}
	else if(rr_mm < 0.5*dem[kk].dd
		 && rr_mp < 0.5*dem[kk].dd
		 && rr_pm < 0.5*dem[kk].dd
		 && rr_pp>= 0.5*dem[kk].dd){
			pp_yp = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xp, 2.0));
			pp_xp = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_yp, 2.0));
			tht   = fabs(atan2(pp_yp, dis_xp)-atan2(dis_yp, pp_xp));
			tht   = MIN(tht, 2.0*pi-tht);
			vol = 1.0
				- 0.5*fabs(dis_xp-pp_xp)*para.idx
					 *fabs(dis_yp-pp_yp)*para.idy
				- 0.5*fabs(dis_xp*dis_yp - pp_xp*pp_yp)*para.idx*para.idy
				+0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
		
		// printf("t = %lf   v = %lf\n",tht,vol);
	}
	else if(rr_mm>= 0.5*dem[kk].dd
		 && rr_mp>= 0.5*dem[kk].dd
		 && rr_pm>= 0.5*dem[kk].dd
		 && rr_pp < 0.5*dem[kk].dd){
			pp_yp = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xp, 2.0));
			pp_xp = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_yp, 2.0));
			tht   = fabs(atan2(pp_yp, dis_xp)-atan2(dis_yp, pp_xp));
			tht   = MIN(tht, 2.0*pi-tht);
			vol = 0.5*fabs(dis_xp-pp_xp)*para.idx
					 *fabs(dis_yp-pp_yp)*para.idy
				- 0.5*fabs(dis_xp*dis_yp - pp_xp*pp_yp)*para.idx*para.idy
				+0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
	}
	else if(rr_mm>= 0.5*dem[kk].dd
		 && rr_mp>= 0.5*dem[kk].dd
		 && rr_pm < 0.5*dem[kk].dd
		 && rr_pp>= 0.5*dem[kk].dd){
			pp_ym = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xm, 2.0));
			pp_xp = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_yp, 2.0));
			tht   = fabs(atan2(pp_ym, dis_xm)-atan2(dis_yp, pp_xp));
			tht   = MIN(tht, 2.0*pi-tht);
			vol = 0.5*fabs(dis_xm-pp_xp)*para.idx
					 *fabs(dis_yp-pp_ym)*para.idy
				- 0.5*fabs(dis_xm*dis_yp - pp_xp*pp_ym)*para.idx*para.idy
				+0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
	}
	else if(rr_mm>= 0.5*dem[kk].dd
		 && rr_mp < 0.5*dem[kk].dd
		 && rr_pm>= 0.5*dem[kk].dd
		 && rr_pp>= 0.5*dem[kk].dd){
			pp_yp = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xp, 2.0));
			pp_xm = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_ym, 2.0));
			tht   = fabs(atan2(pp_yp, dis_xp)-atan2(dis_ym, pp_xm));
			tht   = MIN(tht, 2.0*pi-tht);
			vol = 0.5*fabs(dis_xp-pp_xm)*para.idx
					 *fabs(dis_ym-pp_yp)*para.idy
				- 0.5*fabs(dis_xp*dis_ym - pp_xm*pp_yp)*para.idx*para.idy
				+0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
	}
	else if(rr_mm < 0.5*dem[kk].dd
		 && rr_mp>= 0.5*dem[kk].dd
		 && rr_pm>= 0.5*dem[kk].dd
		 && rr_pp>= 0.5*dem[kk].dd){
			pp_ym = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xm, 2.0));
			pp_xm = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_ym, 2.0));
			tht   = fabs(atan2(pp_ym, dis_xm)-atan2(dis_ym, pp_xm));
			tht   = MIN(tht, 2.0*pi-tht);
			vol = 0.5*fabs(dis_xm-pp_xm)*para.idx
					 *fabs(dis_ym-pp_ym)*para.idy
				- 0.5*fabs(dis_xm*dis_ym - pp_xm*pp_ym)*para.idx*para.idy
				+0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
		
		// printf("t = %lf   v = %lf\n",tht,vol);
	}
	else if(rr_mm>= 0.5*dem[kk].dd
		 && rr_mp>= 0.5*dem[kk].dd
		 && rr_pm < 0.5*dem[kk].dd
		 && rr_pp < 0.5*dem[kk].dd){
			pp_yp = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xp, 2.0));
			pp_ym = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xm, 2.0));
			tht   = fabs(atan2(pp_ym, dis_xm)-atan2(pp_yp, dis_xp));
			tht   = MIN(tht, 2.0*pi-tht);
			vol = 0.5*fabs(pp_yp + pp_ym - 2.0*dis_yp)*para.idy
				- 0.5*fabs(dis_xp*pp_ym - dis_xm*pp_yp)*para.idx*para.idy
				+0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
	}
	else if(rr_mm < 0.5*dem[kk].dd
		 && rr_mp < 0.5*dem[kk].dd
		 && rr_pm>= 0.5*dem[kk].dd
		 && rr_pp>= 0.5*dem[kk].dd){
			pp_yp = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xp, 2.0));
			pp_ym = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_xm, 2.0));
			tht   = fabs(atan2(pp_ym, dis_xm)-atan2(pp_yp, dis_xp));
			tht   = MIN(tht, 2.0*pi-tht);
			vol = 0.5*fabs(pp_yp + pp_ym - 2.0*dis_ym)*para.idy
				- 0.5*fabs(dis_xp*pp_ym - dis_xm*pp_yp)*para.idx*para.idy
				+0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
	}
	else if(rr_mm>= 0.5*dem[kk].dd
		 && rr_mp < 0.5*dem[kk].dd
		 && rr_pm>= 0.5*dem[kk].dd
		 && rr_pp < 0.5*dem[kk].dd){
			pp_xp = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_yp, 2.0));
			pp_xm = -sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_ym, 2.0));
			tht   = fabs(atan2(dis_yp, pp_xp)-atan2(dis_ym, pp_xm));
			tht   = MIN(tht, 2.0*pi-tht);
			vol = 0.5*fabs(pp_xp + pp_xm - 2.0*dis_xp)*para.idy
				- 0.5*fabs(pp_xp*dis_ym - pp_xm*dis_yp)*para.idx*para.idy
				+0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
	}
	else if(rr_mm < 0.5*dem[kk].dd
		 && rr_mp>= 0.5*dem[kk].dd
		 && rr_pm < 0.5*dem[kk].dd
		 && rr_pp>= 0.5*dem[kk].dd){
			pp_xp = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_yp, 2.0));
			pp_xm = +sqrt(pow(0.5*dem[kk].dd, 2.0) - pow(dis_ym, 2.0));
			tht   = fabs(atan2(dis_yp, pp_xp)-atan2(dis_ym, pp_xm));
			tht   = MIN(tht, 2.0*pi-tht);
			vol = 0.5*fabs(pp_xp + pp_xm - 2.0*dis_xm)*para.idy
				- 0.5*fabs(pp_xp*dis_ym - pp_xm*dis_yp)*para.idx*para.idy
				+0.25*pow(dem[kk].dd, 2.0)*pi*tht/(2.0*pi)*para.idx*para.idy;
		
		// printf("t = %lf   v = %lf\n",tht,vol);
	}
	
	return(vol);
}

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
	int kk;
	
	int radius;
	int ti, tj;
	int ni, nj;
	int    tmp_ii, tmp_jj;
	double dis_xm, dis_ym;
	double dis_xp, dis_yp;
	double rr_mm, rr_mp, rr_pm, rr_pp;
	double rr_ti, rr_tj, rr;
	double vx, vy, fx, fy;
	double vol, dvol;
	double tt_fx, tt_fy, tt_fm;
	double pp_xm, pp_xp, pp_ym, pp_yp, tht;
	double ss_11, ss_12;
	double ss_21, ss_22;
	double dhdx,  dhdy;
	
	ni = nj = 4;
	dvol = 1.0/(double)(ni*nj);
	vol = 0.0;
	
	
	initial_ta(taa, tax);
	initial_ta(saa, sax);
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	private(ii, jj, ti, tj, tmp_ii, tmp_jj) \
	private(dis_xm, dis_xp, dis_ym, dis_yp) \
	private(rr_mm, rr_mp, rr_pm, rr_pp, rr_ti, rr_tj, rr) \
	private(vol, radius) \
	private(vx, vy, fx, fy) \
	private(pp_xm, pp_xp, pp_ym, pp_yp, tht) \
	private(tt_fx, tt_fy, tt_fm) \
	private(ss_11, ss_12, ss_21, ss_22) \
	private(dhdx, dhdy)
	#endif
	for(kk=0; kk<para.np; kk++){

		radius = (int)(0.5*dem[kk].dd*para.idx) + 3;
		
		tt_fx = 0.0;
		tt_fy = 0.0;
		tt_fm = 0.0;
		
		for(jj = -radius; jj <= radius; jj++){
		for(ii = -radius; ii <= radius; ii++){
			
			if(sqrt(ii*ii+jj*jj)>radius) continue;
			
			tmp_ii = (int)(yyy[kk].xx*para.idx+2.0) + ii;
			tmp_jj = (int)(yyy[kk].yy*para.idy+2.0) + jj;
			
			if(tmp_ii >= 0 && tmp_ii < para.nx+4
			&& tmp_jj >= 0 && tmp_jj < para.ny+4){
				
				// @ cell centre
				dis_xm = ((double)tmp_ii - 2.0)*para.dx - yyy[kk].xx;
				dis_xp = ((double)tmp_ii - 1.0)*para.dx - yyy[kk].xx;
				dis_ym = ((double)tmp_jj - 2.0)*para.dy - yyy[kk].yy;
				dis_yp = ((double)tmp_jj - 1.0)*para.dy - yyy[kk].yy;
				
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
				
				taa[kk][tmp_jj][tmp_ii] += vol;
				
			// }
			
			// if(tmp_ii >= 0 && tmp_ii < para.nx+4
			// && tmp_jj >= 0 && tmp_jj < para.ny+4){	
			
				// @ x of eular grid 
				dis_xm = ((double)tmp_ii - 1.5)*para.dx - yyy[kk].xx;
				dis_xp = ((double)tmp_ii - 0.5)*para.dx - yyy[kk].xx;
				dis_ym = ((double)tmp_jj - 2.0)*para.dy - yyy[kk].yy;
				dis_yp = ((double)tmp_jj - 1.0)*para.dy - yyy[kk].yy;
				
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
				
				tax[kk][tmp_jj][tmp_ii].xx += vol;
				
			// }
			
			// if(tmp_ii >= 0 && tmp_ii < para.nx+4
			// && tmp_jj >= 0 && tmp_jj < para.ny+4){	
			
				// @ y of eular grid 
				dis_xm = ((double)tmp_ii - 2.0)*para.dx - yyy[kk].xx;
				dis_xp = ((double)tmp_ii - 1.0)*para.dx - yyy[kk].xx;
				dis_ym = ((double)tmp_jj - 1.5)*para.dy - yyy[kk].yy;
				dis_yp = ((double)tmp_jj - 0.5)*para.dy - yyy[kk].yy;
				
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
				
				tax[kk][tmp_jj][tmp_ii].yy += vol;
				
			}
			
		}
		}
		
		
		boundary_ta(ii, jj, kk, taa, tax);
		
		
		for(jj = -radius; jj <= radius; jj++){
		for(ii = -radius; ii <= radius; ii++){
			
			if(sqrt(ii*ii+jj*jj)>radius) continue;
			
			tmp_ii = (int)(yyy[kk].xx*para.idx+2) + ii;
			tmp_jj = (int)(yyy[kk].yy*para.idy+2) + jj;
			
			if(tmp_ii >= 0 && tmp_ii < para.nx+4
			&& tmp_jj >= 0 && tmp_jj < para.ny+4){
				
				// @ cell centre
				
				vol = 0.0;
				
				for(tj = -1; tj <= 1; tj++){
				for(ti = -1; ti <=1; ti++){
					if(tmp_ii + ti >= 0 && tmp_ii + ti < para.nx+4
					&& tmp_jj + tj >= 0 && tmp_jj + tj < para.ny+4){
						vol += taa[kk][tmp_jj + tj][tmp_ii + ti]
							  *smooth[tj+2][ti+2];
					}
				}
				}
				
				saa[kk][tmp_jj][tmp_ii] += vol;
				#pragma omp atomic
				aaa    [tmp_jj][tmp_ii] += vol;
				
			// }
			
			// if(tmp_ii >= 0 && tmp_ii < para.nx+4
			// && tmp_jj >= 0 && tmp_jj < para.ny+4){	
			
				// @ x of eular grid 
				vol = 0.0;
				
				for(tj = -1; tj <= 1; tj++){
				for(ti = -1; ti <= 1; ti++){
					if(tmp_ii + ti >= 0 && tmp_ii + ti < para.nx+4
					&& tmp_jj + tj >= 0 && tmp_jj + tj < para.ny+4){
						vol += tax[kk][tmp_jj + tj][tmp_ii + ti].xx
							  *smooth[tj+2][ti+2];
					}
				}
				}
				
				rr_ti = ((double)tmp_ii - 1.0)*para.dx - yyy[kk].xx;
				rr_tj = ((double)tmp_jj - 1.5)*para.dy - yyy[kk].yy;
				rr    = sqrt(pow(rr_ti, 2.0) + pow(rr_tj, 2.0));
				vx    = vvv[kk].xx - omg[kk]*rr*sin(atan2(rr_tj, rr_ti));
				fx    = vx-uu3[tmp_jj][tmp_ii].xx;
				
				sax[kk][tmp_jj][tmp_ii].xx += vol;
				#pragma omp atomic
				aax    [tmp_jj][tmp_ii].xx += vol;
				#pragma omp atomic
				vvx    [tmp_jj][tmp_ii].xx += vol*fx;
				
				
				// printf("fx = %le\n", +fx*vol*para.dx*para.dy);
				
			// }
			
			// if(tmp_ii >= 0 && tmp_ii < para.nx+4
			// && tmp_jj >= 0 && tmp_jj < para.ny+4){	
			
				// @ y of eular grid 
				vol = 0.0;
				
				for(tj = -1; tj <= 1; tj++){
				for(ti = -1; ti <= 1; ti++){
					if(tmp_ii + ti >= 0 && tmp_ii + ti < para.nx+4
					&& tmp_jj + tj >= 0 && tmp_jj + tj < para.ny+4){
						vol += tax[kk][tmp_jj + tj][tmp_ii + ti].yy
							  *smooth[tj+2][ti+2];
					}
				}
				}
				
				rr_ti = ((double)tmp_ii - 1.5)*para.dx - yyy[kk].xx;
				rr_tj = ((double)tmp_jj - 1.0)*para.dy - yyy[kk].yy;
				rr    = sqrt(pow(rr_ti, 2.0) + pow(rr_tj, 2.0));
				vy    = vvv[kk].yy + omg[kk]*rr*cos(atan2(rr_tj, rr_ti));
				fy    = vy-uu3[tmp_jj][tmp_ii].yy;
				
				sax[kk][tmp_jj][tmp_ii].yy += vol;
				#pragma omp atomic
				aax    [tmp_jj][tmp_ii].yy += vol;
				#pragma omp atomic
				vvx    [tmp_jj][tmp_ii].yy += vol*fy;			
				
			}
		}
		}
		
		// boundary_ta(ii, jj, kk, saa, sax);
		
		for(jj = -radius; jj <= radius; jj++){
		for(ii = -radius; ii <= radius; ii++){
			
			if(sqrt(ii*ii+jj*jj)>radius) continue;
			
			tmp_ii = (int)(yyy[kk].xx*para.idx+2) + ii;
			tmp_jj = (int)(yyy[kk].yy*para.idy+2) + jj;
			
			if(tmp_ii >= 2 && tmp_ii < para.nx+2
			&& tmp_jj >= 2 && tmp_jj < para.ny+2){
				
				rr_ti = ((double)tmp_ii - 1.5)*para.dx - yyy[kk].xx;
				rr_tj = ((double)tmp_jj - 1.5)*para.dy - yyy[kk].yy;
				rr    = sqrt(pow(rr_ti, 2.0) + pow(rr_tj, 2.0));
				
				dhdx  = sax[kk][tmp_jj][tmp_ii].xx-sax[kk][tmp_jj  ][tmp_ii-1].xx; 
				dhdy  = sax[kk][tmp_jj][tmp_ii].yy-sax[kk][tmp_jj-1][tmp_ii  ].yy;
				dhdx *= para.idx; 
				dhdy *= para.idy;
				
				
				ss_11 = - ppp[tmp_jj  ][tmp_ii  ] * para.ro
						+(uu3[tmp_jj  ][tmp_ii  ].xx-uu3[tmp_jj  ][tmp_ii-1].xx)*para.idx*para.mu*2.0;
						
				ss_12 = +(uu3    [tmp_jj  ][tmp_ii-1].xx-uu3    [tmp_jj-1][tmp_ii-1].xx)*para.idy*para.mu*0.25
						*(sax[kk][tmp_jj  ][tmp_ii-1].xx-sax[kk][tmp_jj-1][tmp_ii-1].xx)*para.idy
						+(uu3    [tmp_jj  ][tmp_ii  ].xx-uu3    [tmp_jj-1][tmp_ii  ].xx)*para.idy*para.mu*0.25
						*(sax[kk][tmp_jj  ][tmp_ii  ].xx-sax[kk][tmp_jj-1][tmp_ii  ].xx)*para.idy
						+(uu3    [tmp_jj+1][tmp_ii-1].xx-uu3    [tmp_jj  ][tmp_ii-1].xx)*para.idy*para.mu*0.25
						*(sax[kk][tmp_jj+1][tmp_ii-1].xx-sax[kk][tmp_jj  ][tmp_ii-1].xx)*para.idy
						+(uu3    [tmp_jj+1][tmp_ii  ].xx-uu3    [tmp_jj  ][tmp_ii  ].xx)*para.idy*para.mu*0.25
						*(sax[kk][tmp_jj+1][tmp_ii  ].xx-sax[kk][tmp_jj  ][tmp_ii  ].xx)*para.idy
				
						+(uu3    [tmp_jj-1][tmp_ii  ].yy-uu3    [tmp_jj-1][tmp_ii-1].yy)*para.idx*para.mu*0.25
						*(sax[kk][tmp_jj  ][tmp_ii-1].xx-sax[kk][tmp_jj-1][tmp_ii-1].xx)*para.idy
						+(uu3    [tmp_jj-1][tmp_ii+1].yy-uu3    [tmp_jj-1][tmp_ii  ].yy)*para.idx*para.mu*0.25
						*(sax[kk][tmp_jj  ][tmp_ii  ].xx-sax[kk][tmp_jj-1][tmp_ii  ].xx)*para.idy
						+(uu3    [tmp_jj  ][tmp_ii  ].yy-uu3    [tmp_jj  ][tmp_ii-1].yy)*para.idx*para.mu*0.25
						*(sax[kk][tmp_jj+1][tmp_ii-1].xx-sax[kk][tmp_jj  ][tmp_ii-1].xx)*para.idy
						+(uu3    [tmp_jj  ][tmp_ii+1].yy-uu3    [tmp_jj  ][tmp_ii  ].yy)*para.idx*para.mu*0.25
						*(sax[kk][tmp_jj+1][tmp_ii  ].xx-sax[kk][tmp_jj  ][tmp_ii  ].xx)*para.idy;
						
				ss_21 = +(uu3    [tmp_jj  ][tmp_ii-1].xx-uu3    [tmp_jj-1][tmp_ii-1].xx)*para.idy*para.mu*0.25
						*(sax[kk][tmp_jj-1][tmp_ii  ].yy-sax[kk][tmp_jj-1][tmp_ii-1].yy)*para.idx
						+(uu3    [tmp_jj  ][tmp_ii  ].xx-uu3    [tmp_jj-1][tmp_ii  ].xx)*para.idy*para.mu*0.25
						*(sax[kk][tmp_jj-1][tmp_ii+1].yy-sax[kk][tmp_jj-1][tmp_ii  ].yy)*para.idx
						+(uu3    [tmp_jj+1][tmp_ii-1].xx-uu3    [tmp_jj  ][tmp_ii-1].xx)*para.idy*para.mu*0.25
						*(sax[kk][tmp_jj  ][tmp_ii  ].yy-sax[kk][tmp_jj  ][tmp_ii-1].yy)*para.idx
						+(uu3    [tmp_jj+1][tmp_ii  ].xx-uu3    [tmp_jj  ][tmp_ii  ].xx)*para.idy*para.mu*0.25
						*(sax[kk][tmp_jj  ][tmp_ii+1].yy-sax[kk][tmp_jj  ][tmp_ii  ].yy)*para.idx
						
						+(uu3    [tmp_jj-1][tmp_ii  ].yy-uu3    [tmp_jj-1][tmp_ii-1].yy)*para.idx*para.mu*0.25
						*(sax[kk][tmp_jj-1][tmp_ii  ].yy-sax[kk][tmp_jj-1][tmp_ii-1].yy)*para.idx
						+(uu3    [tmp_jj-1][tmp_ii+1].yy-uu3    [tmp_jj-1][tmp_ii  ].yy)*para.idx*para.mu*0.25
						*(sax[kk][tmp_jj-1][tmp_ii+1].yy-sax[kk][tmp_jj-1][tmp_ii  ].yy)*para.idx
						+(uu3    [tmp_jj  ][tmp_ii  ].yy-uu3    [tmp_jj  ][tmp_ii-1].yy)*para.idx*para.mu*0.25
						*(sax[kk][tmp_jj  ][tmp_ii  ].yy-sax[kk][tmp_jj  ][tmp_ii-1].yy)*para.idx
						+(uu3    [tmp_jj  ][tmp_ii+1].yy-uu3    [tmp_jj  ][tmp_ii  ].yy)*para.idx*para.mu*0.25
						*(sax[kk][tmp_jj  ][tmp_ii+1].yy-sax[kk][tmp_jj  ][tmp_ii  ].yy)*para.idx;
				
				ss_22 = - ppp[tmp_jj  ][tmp_ii  ] * para.ro
						+(uu3[tmp_jj  ][tmp_ii  ].yy-uu3[tmp_jj-1][tmp_ii  ].yy)*para.idy*para.mu*2.0;
				
				
				fx =-dhdx*ss_11
					-ss_12;
				
				fy =-ss_21
					-dhdy*ss_22;
				
				tt_fx += +fx*para.dx*para.dy;
				tt_fy += +fy*para.dx*para.dy;
				// tt_fm += +fx*para.dx*para.dy*rr*sin(atan2(rr_tj, rr_ti))
						 // -fy*para.dx*para.dy*rr*cos(atan2(rr_tj, rr_ti));
						 
						 
				vx    = vvv[kk].xx - omg[kk]*rr*sin(atan2(rr_tj, rr_ti));
				vy    = vvv[kk].yy + omg[kk]*rr*cos(atan2(rr_tj, rr_ti));
				
				fx    = +vx
						-0.5*uu3[tmp_jj  ][tmp_ii-1].xx
						-0.5*uu3[tmp_jj  ][tmp_ii  ].xx;
				
				fy    = +vy
						-0.5*uu3[tmp_jj-1][tmp_ii  ].yy
						-0.5*uu3[tmp_jj  ][tmp_ii  ].yy;
				
				tt_fm -= (-fx*sin(atan2(rr_tj, rr_ti))+fy*cos(atan2(rr_tj, rr_ti)))
						  *saa[kk][tmp_jj][tmp_ii]*rr*para.dx*para.dy*para.ro*para.idT;
				
			}
			
		}
		}
		
		fsf[kk].xx = tt_fx;
		fsf[kk].yy = tt_fy;
		fsm[kk]    = tt_fm;
		
	}
	
	
	// #ifdef _OPENMP
	// #pragma omp parallel for\
	// private(ii, kk) \
	// private(rr_ti, rr_tj, rr) \
	// private(vx, vy, fx, fy) \
	// reduction(+: vol, tt_fx, tt_fy)
	// #endif
	// for(jj=0; jj<para.ny+4; jj++){
	// for(ii=0; ii<para.nx+4; ii++){
		// vol = 0.0;
		// for(kk=0; kk<para.np; kk++){
			// vol += saa[kk][jj][ii];
		// }
		// aaa[jj][ii] = vol;
		
		// vol   = 0.0;
		// tt_fx = 0.0;
		// for(kk=0; kk<para.np; kk++){
			// rr_ti = ((double)ii - 1.0)*para.dx - yyy[kk].xx;
			// rr_tj = ((double)jj - 1.5)*para.dy - yyy[kk].yy;
			// rr    = sqrt(pow(rr_ti, 2.0) + pow(rr_tj, 2.0));
			// vx    = vvv[kk].xx - omg[kk]*rr*sin(atan2(rr_tj, rr_ti));
			// fx    = vx-uu3[jj][ii].xx;
			
			// vol  +=sax[kk][jj][ii].xx;
			// tt_fx+=sax[kk][jj][ii].xx*fx;
		// }
		// aax[jj][ii].xx = vol;
		// vvx[jj][ii].xx = tt_fx;
		
		// vol   = 0.0;
		// tt_fy = 0.0;
		// for(kk=0; kk<para.np; kk++){
			// rr_ti = ((double)ii - 1.5)*para.dx - yyy[kk].xx;
			// rr_tj = ((double)jj - 1.0)*para.dy - yyy[kk].yy;
			// rr    = sqrt(pow(rr_ti, 2.0) + pow(rr_tj, 2.0));
			// vy    = vvv[kk].yy + omg[kk]*rr*cos(atan2(rr_tj, rr_ti));
			// fy    = vy-uu3[jj][ii].yy;
			
			// vol  +=sax[kk][jj][ii].yy;
			// tt_fy+=sax[kk][jj][ii].yy*fy;
		// }
		// aax[jj][ii].yy = vol;
		// vvx[jj][ii].yy = tt_fy;
		
	// }
	// }
	
}

