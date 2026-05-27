extern void initial_ta(double ***, coord ***);

void ptcl_frc_04(
	dem_fnc *dem, 
	coord   *yyy, coord  *vvv, double *omg,
	coord   *fsf, double *fsm, 
	double ***saa, coord ***sax, 
	coord **uu3, double **ppp)
{	
	int ii, jj;
	int para_ny_2 = para.ny+2;
	int para_nx_2 = para.nx+2;
	int kk;
	
	int gi, gj;
	int ei, ej;
	double px, py;
	double rr_ti, rr_tj, rr, rd;
	double vx, vy, fx, fy;
	double ss_11, ss_12;
	double ss_21, ss_22;
	double dhdx,  dhdy;
	
	
	initial_fs(fsf, fsm);
	
	#ifdef _OPENMP
	#pragma novector omp parallel for \
	default(none) \
	private(ii, jj, kk) \
	private(rr_ti, rr_tj, rr, rd) \
	private(gi, gj, ei, ej) \
	private(vx, vy, fx, fy, px, py) \
	private(ss_11, ss_12, ss_21, ss_22) \
	private(dhdx, dhdy) \
	shared(para, para_nx_2, para_ny_2) \
	shared(dem, yyy, vvv, omg, saa, sax, ppp, uu3, fsf, fsm)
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
			
			if(ii >= 2 && ii < para_nx_2
			&& jj >= 2 && jj < para_ny_2
			&& rr < rd){	
			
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
				// fsm[kk] += +fx*para.dx*para.dy*rr*sin(atan2(rr_tj, rr_ti))
						   // -fy*para.dx*para.dy*rr*cos(atan2(rr_tj, rr_ti));
						 
						 
				vx    = vvv[kk].xx - omg[kk]*rr*sin(atan2(rr_tj, rr_ti));
				vy    = vvv[kk].yy + omg[kk]*rr*cos(atan2(rr_tj, rr_ti));
				
				fx    = +vx
						-0.5*uu3[jj  ][ii-1].xx
						-0.5*uu3[jj  ][ii  ].xx;
				
				fy    = +vy
						-0.5*uu3[jj-1][ii  ].yy
						-0.5*uu3[jj  ][ii  ].yy;
				
				fsm[kk] -= (-fx*sin(atan2(rr_tj, rr_ti))
							+fy*cos(atan2(rr_tj, rr_ti)))
						  *saa[kk][jj][ii]*rr*para.dx*para.dy*para.ro*para.idT;
				
			}
		}
		}	
	}
	
	
}

