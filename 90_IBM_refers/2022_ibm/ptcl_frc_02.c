extern void boundary_ta(int, int, int, double ***, coord ***);

void ptcl_frc_02(
	dem_fnc *dem, 
	coord   *yyy, 
	double **smooth,
	double ***taa, coord ***tax, 
	double ***saa, coord ***sax)
{	
	// double pi = 4.0*atan(1.0);
	
	int ii, jj, kk;
	int para_ny_4 = para.ny+4;
	int para_nx_4 = para.nx+4;
	int para_ny_2 = para.ny+2;
	int para_nx_2 = para.nx+2;
	
	int ti, tj;
	int gi, gj;
	int ei, ej;
	double px, py;	
	double rr_ti, rr_tj, rr, rd;
	
	
	initial_ta(saa, sax);
	
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj, kk) \
	shared(para, taa, tax)
	#endif
	for(kk=0; kk<para.np; kk++){
		boundary_ta(ii, jj, kk, taa, tax);
	}
	
	
	#ifdef _OPENMP
	#pragma novector omp parallel for \
	default(none) \
	private(ii, jj, kk) \
	private(ti, tj) \
	private(rr_ti, rr_tj, rr, rd, px, py) \
	private(gi, gj, ei, ej) \
	shared(para, para_nx_2, para_ny_2, para_nx_4, para_ny_4) \
	shared(yyy, dem, saa, taa, smooth, sax, tax)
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
				
							
				for(tj = -1; tj <= 1; tj++){
				for(ti = -1; ti <= 1; ti++){
					if(ii + ti >= 0 && ii + ti < para_nx_4
					&& jj + tj >= 0 && jj + tj < para_ny_4){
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
		}
	}
	
}


