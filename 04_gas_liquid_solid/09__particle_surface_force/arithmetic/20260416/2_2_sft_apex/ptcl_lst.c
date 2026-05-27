void ptcl_lst(coord1 *yyy, dem_cell **demc, int *nxt)
{	
	int ii, jj, kk;
	int para_np_4 = para.np+4;
	int ci, cj;
	int lastprev;

	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj)\
	shared(para, demc)
	#endif
	for(jj=0; jj<para.cy; jj++)
	for(ii=0; ii<para.cx; ii++){
		demc[jj][ii].first = -1;
		demc[jj][ii].last  = -1;
	}
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(kk) \
	shared(para, para_np_4, nxt)
	#endif
	for(kk=0; kk<para_np_4; kk++){
		nxt[kk] = -1;
	}
		
	#ifdef _OPENMP
	#pragma novector omp parallel for \
	default(none) \
	private(kk, ci, cj, lastprev) \
	shared(para, yyy, demc, nxt)
	#endif
	for(kk=0; kk<para.np; kk++){
		
		ci = (yyy->xx[kk] + 0.5*para.lx )/ para.icx;
		cj = (yyy->yy[kk] + 0.5*para.ly )/ para.icy;
		if (0<=ci && ci < para.cx && 0<=cj && cj<para.cy){
			
			// printf("kk=%d\n",kk);
			// printf("yx=%lf  yy=%lf\n", yyy[kk].xx, yyy[kk].yy);
			// printf("ci=%d/%d  cj=%d/%d\n", ci, para.cx, cj, para.cy);

			#ifdef _OPENMP
			#pragma omp critical
			#endif
			{
				lastprev = demc[cj][ci].last;
				demc[cj][ci].last = kk;
			}

			if(lastprev == -1){
				demc[cj][ci].first = kk;
			}
			else{
				nxt[lastprev] = kk;
			}
			
		}
		else{
			printf("kk=%d\n",kk);
			printf("yx=%lf  yy=%lf\n", yyy->xx[kk], yyy->yy[kk]);
			printf("ci=%d/%d  cj=%d/%d\n", ci, para.cx, cj, para.cy);		
			}	
	}
}

