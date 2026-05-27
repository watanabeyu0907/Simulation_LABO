void ptcl_force(
	dem_fnc *dem, 
	coord1 *yy1, coord1 *yy2, coord1 *vv2, 
	double *th1, double *th2, double *omg,
	int kk, int ll, int mm, 
	double ss, double cc, 
	double r1, double r2, double dis, 
	double yyn, double yyt, double vvn, double vvt, double hhn, double hht, 
	double *ffx, double *ffy, double *ffm,
	int mode)
{
	
	puts("  !!!!! colision !!!!!");
	// puts("  !!!!! colision !!!!!");
	// puts("  !!!!! colision !!!!!");
	
	yyn = +((yy2->xx[kk] - yy1->xx[kk]) - (yy2->xx[ll] - yy1->xx[ll]))*cc
		  +((yy2->yy[kk] - yy1->yy[kk]) - (yy2->yy[ll] - yy1->yy[ll]))*ss;
	yyt = -((yy2->xx[kk] - yy1->xx[kk]) - (yy2->xx[ll] - yy1->xx[ll]))*ss
		  +((yy2->yy[kk] - yy1->yy[kk]) - (yy2->yy[ll] - yy1->yy[ll]))*cc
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
	
	
	printf("yy1[%d].xx: %3.6f, yy1[%d].yy: %3.6f, th1[%d]: %3.6f\n", kk, yy1->xx[kk], kk, yy1->yy[kk] , kk, th1[kk] );
	printf("yy2[%d].xx: %3.6f, yy2[%d].yy: %3.6f, th2[%d]: %3.6f\n", kk, yy2->xx[kk], kk, yy2->yy[kk] , kk, th2[kk] );
	printf("yy1[%d].xx: %3.6f, yy1[%d].yy: %3.6f, th1[%d]: %3.6f\n", ll, yy1->xx[ll], ll, yy1->yy[ll] , ll, th1[ll] );
	printf("yy2[%d].xx: %3.6f, yy2[%d].yy: %3.6f, th2[%d]: %3.6f\n", ll, yy2->xx[ll], ll, yy2->yy[ll] , ll, th2[ll] );
	printf("omg[%d]: %3.6f, omg[%d]: %3.6f\n", kk, omg[kk], ll, omg[ll] );
	printf("ss: %3.6f, cc: %3.6f, r1: %3.6f, r2:%3.6f, dis: %3.6f \n", ss, cc, r1, r2 ,dis);
	printf("dem[%d].ft[%d]: %3.6f dem[%d].ft[%d]: %3.6f \n", kk, mm, dem[kk].fn[mm], kk, mm, dem[kk].ft[mm] );	
	printf("yyn: %3.6f yyt: %3.6f \n", yyn, yyt );
	printf("vvn: %3.6f vvt: %3.6f \n", vvn, vvt );
	printf("hhn: %3.6f hht: %3.6f \n", hhn, hht );
	
	
	if(mode == 1){
		dem[kk].fn[mm] += para.kn*yyn;
		dem[kk].ft[mm] += para.kt*yyt;
		printf("Added, dem[%d].ft[%d]: %3.6f dem[%d].ft[%d]: %3.6f \n", kk, mm, dem[kk].fn[mm], kk, mm, dem[kk].ft[mm] );	
		
	}
	
	if(fabs(hht)-0.5*fabs(hhn)>0.0){
		hht = +0.5*(double)SGN(hht)*fabs(hhn);
		printf("Maxfric_hhn: %3.6f hht: %3.6f \n", hhn, hht );

	}
	
	*ffx = - hhn*cc + hht*ss;
	*ffy = - hhn*ss - hht*cc;	
	*ffm = - hht;
	
}

void ptcl_col(
	dem_fnc *dem, dem_cell **dec, int *nxt, 
	coord1 *yy1, coord1 *yy2, coord1 *vv2,
	double *th1, double *th2, double *omg,
	coord1 *cf2, double *cm2,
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
		
		cf2->xx[kk] = 0.0;
		cf2->yy[kk] = 0.0;
		cm2[kk]    = 0.0;

		ffx = 0.0;
		ffy = 0.0;
		ffm = 0.0;
		
		r1 = 0.5*dem[kk].dd;
		
		ci = (yy2->xx[kk] + 0.5*para.lx)/ para.icx;
		cj = (yy2->yy[kk] + 0.5*para.ly)/ para.icy;
		
		for(wall_id=0; wall_id<4; wall_id++){
			
			if(wall_id == 0){
				if(ci != 0){
					dem[kk].fn[12 + wall_id] = 0.0;
					dem[kk].ft[12 + wall_id] = 0.0;
					continue;
				}
				gap = 0.5*para.lx + yy2->xx[kk];
				dis = gap - r1;
			}
			if(wall_id == 1){
				if(ci != para.cx - 1){
					dem[kk].fn[12 + wall_id] = 0.0;
					dem[kk].ft[12 + wall_id] = 0.0;
					continue;
				}
				gap = 0.5*para.lx - yy2->xx[kk];
				dis = gap - r1;
			}
			if(wall_id == 2){
				if(cj != 0){
					dem[kk].fn[12 + wall_id] = 0.0;
					dem[kk].ft[12 + wall_id] = 0.0;
					continue;
				}
				gap = 0.5*para.ly + yy2->yy[kk];
				dis = gap - r1;
			}
			if(wall_id == 3){
				if(cj != para.cy - 1){
					dem[kk].fn[12 + wall_id] = 0.0;
					dem[kk].ft[12 + wall_id] = 0.0;
					continue;
				}
				gap = 0.5*para.ly - yy2->yy[kk];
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

				printf("bef cf2[%d].xx: %3.6f, cf2[%d].yy: %3.6f, cm2[%d]:%3.6f \n", kk, cf2->xx[kk], kk, cf2->yy[kk], kk,cm2[kk]);	
				#pragma omp atomic
				cf2->xx[kk] += ffx;
				#pragma omp atomic
				cf2->yy[kk] += ffy;
				#pragma omp atomic
				cm2[kk]    += r1*ffm;
				printf("ffx: %3.6f, ffy: %3.6f, ffm: %3.6f \n", cf2->xx[kk], cf2->yy[kk], cm2[kk]);				
				printf("af cf2[%d].xx: %3.6f, cf2[%d].yy: %3.6f, cm2[%d]:%3.6f \n", kk, cf2->xx[kk], kk, cf2->yy[kk], kk,cm2[kk]);
			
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
					gap = sqrt(pow(yy2->xx[kk] - yy2->xx[ll], 2.0)
							 + pow(yy2->yy[kk] - yy2->yy[ll], 2.0));
					dis = gap - (r1 + r2);
					
					if(dis < 0){
						
						ac = (yy2->xx[ll] - yy2->xx[kk]) / gap;
						as = (yy2->yy[ll] - yy2->yy[kk]) / gap;
						m1 = 0;
						
						for(mm = 0; mm < 12; mm++){
							if(dem[ll].je[mm] == kk){
								m1 = mm;
								break;
							}
						}
						printf("particle collision\n");

						ptcl_force(dem, yy1, yy2, vv2, th1, th2, omg,
							kk, ll, m0, 
							as, ac, 
							r1, r2, dis,
							yyn, yyt, vvn, vvt, hhn, hht, 
							&ffx, &ffy, &ffm, mode);
						
		
						#pragma omp atomic
						cf2->xx[kk] += ffx;
						#pragma omp atomic
						cf2->yy[kk] += ffy;
						#pragma omp atomic
						cm2[kk]    += r1*ffm;
						
						#pragma omp atomic
						cf2->xx[ll] -= ffx;
						#pragma omp atomic
						cf2->yy[ll] -= ffy;	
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

