void ptcl_force(
	dem_fnc *dem, 
	coord *yy1, coord *yy2, coord *vv2, 
	double *th1, double *th2, double *omg,
	int kk, int ll, int mm, 
	double ss, double cc, 
	double r1, double r2, double dis, 
	double yyn, double yyt, double vvn, double vvt, double hhn, double hht, 
	double *ffx, double *ffy, double *ffm,
	int mode)
{
	
	// puts("  !!!!! colision !!!!!");
	// puts("  !!!!! colision !!!!!");
	// puts("  !!!!! colision !!!!!");
	
	yyn = +((yy2[kk].xx - yy1[kk].xx) - (yy2[ll].xx - yy1[ll].xx))*cc
		  +((yy2[kk].yy - yy1[kk].yy) - (yy2[ll].yy - yy1[ll].yy))*ss;
	yyt = -((yy2[kk].xx - yy1[kk].xx) - (yy2[ll].xx - yy1[ll].xx))*ss
		  +((yy2[kk].yy - yy1[kk].yy) - (yy2[ll].yy - yy1[ll].yy))*cc
		  +(th2[kk]-th1[kk])*r1
		  +(th2[ll]-th1[ll])*r2;
		  
	vvn = +(vv2[kk].xx - vv2[ll].xx)*cc
		  +(vv2[kk].yy - vv2[ll].yy)*ss;
	vvt = -(vv2[kk].xx - vv2[ll].xx)*ss
		  +(vv2[kk].yy - vv2[ll].yy)*cc
		  +omg[kk]*r1
		  +omg[ll]*r2;
		  
	if(dem[kk].fn[mm] == 0.0){
		if(yyn != 0.0)	yyt = -yyt*dis/yyn;
		yyn = -dis;		
	}	
	
	// dem[kk].fn[mm] += para.kn*yyn;
	// dem[kk].ft[mm] += para.kt*yyt;
	
	hhn = dem[kk].fn[mm] + para.kn*yyn + para.en*vvn;
	hht = dem[kk].ft[mm] + para.kt*yyt + para.et*vvt;
	
	if(mode == 1){
		dem[kk].fn[mm] += para.kn*yyn;
		dem[kk].ft[mm] += para.kt*yyt;
	}
	
	if(fabs(hht)-0.5*fabs(hhn)>0.0){
		hht = +0.5*(double)SGN(hht)*fabs(hhn);
	}
	
	*ffx = - hhn*cc + hht*ss;
	*ffy = - hhn*ss - hht*cc;	
	*ffm = - hht;
	
}

void ptcl_col(
	dem_fnc *dem, dem_cell **dec, int *nxt, 
	coord *yy1, coord *yy2, coord *vv2,
	double *th1, double *th2, double *omg,
	coord  *cf2, double *cm2,
	int mode)
{	
	int kk, ll, mm;
	int flag, m0, m1;
	int wall_id;
	int ii, jj;
	int ci, cj;
	double as, ss[4]={ 0.0, 0.0, -1.0, 1.0};
	double ac, cc[4]={-1.0, 1.0,  0.0, 0.0};
	double r1, r2;
	double gap, dis;
	double ffx, ffy, ffm;
	double yyn, yyt;
	double vvn, vvt;
	double hhn, hht;
	
	
	
	#ifdef _OPENMP
	#pragma novector omp parallel for \
	default(none) \
	private (kk, ll, mm, flag, m0, m1, wall_id) \
	private (as, ac, r1, r2, gap, dis, ffx, ffy, ffm) \
	private (yyn, yyt, vvn, vvt, hhn, hht) \
	private (ii, jj, ci, cj) \
	shared  (para, cf2, cm2, dem, yy2, yy1, vv2, th1, th2, omg, ss, cc, dec, nxt, mode) \
	schedule (dynamic)
	#endif
	for(kk=0; kk<para.np; kk++){
		
		cf2[kk].xx = 0.0;
		cf2[kk].yy = 0.0;
		cm2[kk]    = 0.0;

		ffx = 0.0;
		ffy = 0.0;
		ffm = 0.0;
		
		r1 = 0.5*dem[kk].dd;
		
		ci = yy2[kk].xx / para.icx;
		cj = yy2[kk].yy / para.icy;
		
		for(wall_id=0; wall_id<4; wall_id++){
			
			if(wall_id == 0){
				if(ci != 0){
					dem[kk].fn[12 + wall_id] = 0.0;
					dem[kk].ft[12 + wall_id] = 0.0;
					continue;
				}
				gap = yy2[kk].xx;
				dis = gap - r1;
			}
			if(wall_id == 1){
				if(ci != para.cx - 1){
					dem[kk].fn[12 + wall_id] = 0.0;
					dem[kk].ft[12 + wall_id] = 0.0;
					continue;
				}
				gap = para.lx - yy2[kk].xx;
				dis = gap - r1;
			}
			if(wall_id == 2){
				if(cj != 0){
					dem[kk].fn[12 + wall_id] = 0.0;
					dem[kk].ft[12 + wall_id] = 0.0;
					continue;
				}
				gap = yy2[kk].yy;
				dis = gap - r1;
			}
			if(wall_id == 3){
				if(cj != para.cy - 1){
					dem[kk].fn[12 + wall_id] = 0.0;
					dem[kk].ft[12 + wall_id] = 0.0;
					continue;
				}
				gap = para.ly - yy2[kk].yy;
				dis = gap - r1;
			}
					
			r2 = 0.0;
			yyn = 0.0; yyt = 0.0;
			vvn = 0.0; vvt = 0.0;
			hhn = 0.0; hht = 0.0;
			
			if(dis < 0){
				ptcl_force(dem, yy1, yy2, vv2, th1, th2, omg,
					kk, para.np + wall_id, 12 + wall_id, 
					ss[wall_id], cc[wall_id], 
					r1, r2, dis,
					yyn, yyt, vvn, vvt, hhn, hht, 
					&ffx, &ffy, &ffm, mode);
	
				#pragma omp atomic
				cf2[kk].xx += ffx;
				#pragma omp atomic
				cf2[kk].yy += ffy;
				#pragma omp atomic
				cm2[kk]    += r1*ffm;
				
			}
			else{
				
				if(mode == 1){
					dem[kk].fn[12 + wall_id] = 0.0;
					dem[kk].ft[12 + wall_id] = 0.0;
				}
			}
		}
		
		for(jj = cj - 1; jj <= cj + 1; jj++){
		for(ii = ci - 1; ii <= ci + 1; ii++){
			
			if(ii>=0 && ii <= para.cx-1
			&& jj>=0 && jj <= para.cy-1){
				
				ll = dec[jj][ii].first;
				while(ll > -1 && ll < kk){
					
					flag = 0;
					
					if(flag == 0){
						for(mm = 0; mm < 12; mm++){
							if(dem[kk].je[mm] == ll){
								flag = 1;
								m0 = mm;
								break;						
							}
						}
					}
					
					if(flag == 0){
						for(mm = 0; mm < 12; mm++){
							if(dem[kk].je[mm] == 0){
								flag = 1;
								m0 = mm;
								if(mode == 1){
									dem[kk].je[mm] = ll;
								}
								break;						
							}
						}
					}
					
					r2 = 0.5*dem[ll].dd;
					gap = sqrt(pow(yy2[kk].xx - yy2[ll].xx, 2.0)
							 + pow(yy2[kk].yy - yy2[ll].yy, 2.0));
					dis = gap - (r1 + r2);
					
					if(dis < 0){
						
						ac = (yy2[ll].xx - yy2[kk].xx) / gap;
						as = (yy2[ll].yy - yy2[kk].yy) / gap;
						m1 = 0;
						
						for(mm = 0; mm < 12; mm++){
							if(dem[ll].je[mm] == kk){
								m1 = mm;
								break;
							}
						}
						
						ptcl_force(dem, yy1, yy2, vv2, th1, th2, omg,
							kk, ll, m0, 
							as, ac, 
							r1, r2, dis,
							yyn, yyt, vvn, vvt, hhn, hht, 
							&ffx, &ffy, &ffm, mode);
						
		
						#pragma omp atomic
						cf2[kk].xx += ffx;
						#pragma omp atomic
						cf2[kk].yy += ffy;
						#pragma omp atomic
						cm2[kk]    += r1*ffm;
						
						#pragma omp atomic
						cf2[ll].xx -= ffx;
						#pragma omp atomic
						cf2[ll].yy -= ffy;	
						#pragma omp atomic
						cm2[ll]    += r2*ffm;
						
						if(mode == 1){
							#ifdef _OPENMP
							#pragma omp critical
							#endif
							{
								dem[ll].fn[m1] = dem[kk].fn[m0];
								dem[ll].ft[m1] = dem[kk].ft[m0];
							}
						}
						
					}
					else{
						
						if(mode == 1){
							dem[kk].fn[m0] = 0.0;
							dem[kk].ft[m0] = 0.0;
							dem[kk].je[m0] = 0;
						}
						
					}
					
					ll = nxt[ll];
					
				}
		
			}
		
		}
		}
		
	}
	
}

