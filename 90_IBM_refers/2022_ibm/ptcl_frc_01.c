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

void ptcl_frc_01(
	dem_fnc *dem, 
	coord   *yyy, 
	double ***taa, coord ***tax)
{	
	// double pi = 4.0*atan(1.0);
	
	int ii, jj;
	int gi, gj;
	int ei, ej;
	int para_ny_4 = para.ny+4;
	int para_nx_4 = para.nx+4;
	int kk;
	
	double px, py;
	double dis_xm, dis_ym;
	double dis_xp, dis_yp;
	double rr_mm, rr_mp, rr_pm, rr_pp;
	double rr_ti, rr_tj, rr, rd;
	double vol;
	double pp_xm, pp_xp, pp_ym, pp_yp, tht;
	
	
	
	vol   = 0.0;
	
	initial_ta(taa, tax);
	
	
	#ifdef _OPENMP
	#pragma novector omp parallel for \
	default(none) \
	private(ii, jj, kk) \
	private(dis_xm, dis_xp, dis_ym, dis_yp) \
	private(rr_mm, rr_mp, rr_pm, rr_pp) \
	private(vol) \
	private(rr_ti, rr_tj, rr, rd, px, py) \
	private(gi, gj, ei, ej) \
	private(pp_xm, pp_xp, pp_ym, pp_yp, tht) \
	shared(para, para_nx_4, para_ny_4) \
	shared(yyy, dem, taa, tax)
	#endif
	for(kk=0; kk<para.np; kk++){
		
		px = yyy[kk].xx;
		py = yyy[kk].yy;
		rd = 0.5*dem[kk].dd + 3.0*sqrt(pow(para.dx,2.0)+pow(para.dy,2.0));
		
		gi = (int)((px - rd)*para.idx) + 2;
		ei = (int)((px + rd)*para.idx) + 2;
		gj = (int)((py - rd)*para.idy) + 2;
		ej = (int)((py + rd)*para.idy) + 2;
		
		for(jj = gj; jj < ej; jj++){
		for(ii = gi; ii < ei; ii++){
			
			rr_ti = ((double)ii - 1.5)*para.dx - yyy[kk].xx;
			rr_tj = ((double)jj - 1.5)*para.dy - yyy[kk].yy;
			rr    = sqrt(pow(rr_ti, 2.0) + pow(rr_tj, 2.0));
			
			if(ii >= 0 && ii < para_nx_4
			&& jj >= 0 && jj < para_ny_4
			&& rr < rd){
				
				// @ cell centre
				dis_xm = ((double)ii - 2.0)*para.dx - px;
				dis_xp = ((double)ii - 1.0)*para.dx - px;
				dis_ym = ((double)jj - 2.0)*para.dy - py;
				dis_yp = ((double)jj - 1.0)*para.dy - py;
				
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
				dis_xm = ((double)ii - 1.5)*para.dx - px;
				dis_xp = ((double)ii - 0.5)*para.dx - px;
				dis_ym = ((double)jj - 2.0)*para.dy - py;
				dis_yp = ((double)jj - 1.0)*para.dy - py;
				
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
				dis_xm = ((double)ii - 2.0)*para.dx - px;
				dis_xp = ((double)ii - 1.0)*para.dx - px;
				dis_ym = ((double)jj - 1.5)*para.dy - py;
				dis_yp = ((double)jj - 0.5)*para.dy - py;
				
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
	}
	
	
}

