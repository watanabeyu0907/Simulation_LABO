#pragma region Functions

static void calc_dltc_ss(int mm, double *dltc)
{
	
	int ii, jj;
	double tmp, aa;
	
	for(jj=-mm; jj<=mm; jj++){
	for(ii=-mm; ii<=mm; ii++){
		aa = sqrt(ii*ii+jj*jj);
		tmp = 0.5*(1.0+cos(pi*MIN(MAX(aa,-mm),mm)/mm))/mm;
		tmp = MIN(MAX(tmp,1.0e-9),1.0-1.0e-9);
		
		dltc[(2*mm+1)*(jj+mm)+ii+mm]=tmp;
	}
	}
}

// static double calc_wei_ss(double mm, double aa, double bb)
// {
// 	double ans;
	
// 	ans = 0.5*(1.0+cos(pi*MIN(MAX(aa,-mm),mm)/mm))/mm;
// 	ans = MIN(MAX(ans,1.0e-9),1.0-1.0e-9);
// 	if(bb > 1.0e-2) ans=0.0;

// 	return (ans);
// }

static void calc_basis_ss(int kk, int ll, double *ff)
{
					
	ff[ 0] = 1.0;
	ff[ 1] = (double)kk;
	ff[ 2] = (double)ll;
	ff[ 3] = (double)kk*kk;
	ff[ 4] = (double)ll*ll;
	ff[ 5] = (double)kk*ll;
}

static void calc_dgesv_ss(double *a6, double *aa6, double *bx6, double *by6, double *c6, double *f6,
							double *a3, double *aa3, double *bx3, double *by3, double *c3, double *f3,
							int *ipv, int cnt, double val1, double val2, int pp, double *ans)
{
	int nj;
	int n1=1, n3=3, n6=6;
	int info;
	double lmd, tmp;
	
	if(cnt>=7){
		if(pp==11||pp==22){
			lmd=0.0;
			tmp=0.0;
			
			for(nj=0;nj<n6;nj++){
				c6[nj]=bx6[nj]+by6[nj];
			}
			memmove(aa6, a6, n6*n6*sizeof(double));
			dgesv(&n6, &n1, aa6, &n6, ipv, c6, &n6, &info);
			
			for(nj=0;nj<n6;nj++){
				lmd+=f6[nj]*c6[nj];
			}
			
			memmove(c6, f6, n6*sizeof(double));
			memmove(aa6, a6, n6*n6*sizeof(double));
			dgesv(&n6, &n1, aa6, &n6, ipv, c6, &n6, &info);
			
			for(nj=0;nj<n6;nj++){
				tmp+=f6[nj]*c6[nj];
			}
			
			lmd/=tmp;
			
			for(nj=0;nj<n6;nj++){
				bx6[nj]-=lmd*f6[nj];
				by6[nj]-=lmd*f6[nj];
			}
			memmove(aa6, a6, n6*n6*sizeof(double));
			dgesv(&n6, &n1, aa6, &n6, ipv, bx6, &n6, &info);
			memmove(aa6, a6, n6*n6*sizeof(double));
			dgesv(&n6, &n1, aa6, &n6, ipv, by6, &n6, &info);
			
			ans[0] = bx6[0];
			ans[1] = by6[0];
		}else if(pp==12||pp==21){
			dgesv(&n6, &n1, a6, &n6, ipv, bx6, &n6, &info);
			ans[0] = bx6[0];
			ans[1] = bx6[0];
		}
	}else if(cnt>=4){
		for(nj=0; nj<n3; nj++){
			memmove(&a3[n3*nj], &a6[n6*nj], n3*sizeof(double));
		}
		memmove(bx3, bx6, n3*sizeof(double));
		memmove(by3, by6, n3*sizeof(double));
		memmove(f3, f6, n3*sizeof(double));
		
		if(pp==11||pp==22){
			lmd=0.0;
			tmp=0.0;
			
			for(nj=0;nj<n3;nj++){
				c3[nj]=bx3[nj]+by3[nj];
			}
			memmove(aa3, a3, n3*n3*sizeof(double));
			dgesv(&n3, &n1, aa3, &n3, ipv, c3, &n3, &info);
			
			for(nj=0;nj<n3;nj++){
				lmd+=f3[nj]*c3[nj];
			}
			
			memmove(c3, f3, n3*sizeof(double));
			memmove(aa3, a3, n3*n3*sizeof(double));
			dgesv(&n3, &n1, aa3, &n3, ipv, c3, &n3, &info);
			
			for(nj=0;nj<n3;nj++){
				tmp+=f3[nj]*c3[nj];
			}
			
			lmd/=tmp;
			
			for(nj=0;nj<n3;nj++){
				bx3[nj]-=lmd*f3[nj];
				by3[nj]-=lmd*f3[nj];
			}
			memmove(aa3, a3, n3*n3*sizeof(double));
			dgesv(&n3, &n1, aa3, &n3, ipv, bx3, &n3, &info);
			memmove(aa3, a3, n3*n3*sizeof(double));
			dgesv(&n3, &n1, aa3, &n3, ipv, by3, &n3, &info);
			
			ans[0] = bx3[0];
			ans[1] = by3[0];
		}else if(pp==12||pp==21){
			dgesv(&n3, &n1, a3, &n3, ipv, bx3, &n3, &info);
			ans[0] = bx3[0];
			ans[1] = bx3[0];
		}
	}
	else{
		ans[0] = val1;
		ans[1] = val2;
	}
}
static void init_mlsmt_ss(double *a6, double *bx6, double *by6, double *f6)
{
	int ii;
	int n6=6;

	for(ii=0; ii<n6*n6; ii++)  a6[ii] = 0.0;
	for(ii=0; ii<n6   ; ii++){bx6[ii] = 0.0;by6[ii] = 0.0;f6[ii] = 0.0;}
}
static void calc_mlsmt_ss(int ii, int jj, int kk, int ll, double wei,
				double *ff, double *a6, double *bx6, double *by6, double *f6,
				tensor *sss, int pp)
{
	int ni, nj;
	int n6=6;
	
	for(nj=0; nj<n6; nj++){
	for(ni=0; ni<n6; ni++){
		a6[n6*nj + ni] += ff[nj]*ff[ni]*wei;
	}
	}
	if(pp==11||pp==22){
		for(nj=0; nj<n6; nj++){
			bx6[nj] += sss->xx[jj+ll][ii+kk]*ff[nj]*wei;
			by6[nj] += sss->yy[jj+ll][ii+kk]*ff[nj]*wei;
		}
	}else if(pp==12||pp==21){
		for(nj=0; nj<n6; nj++){
			bx6[nj] += sss->xy[jj+ll][ii+kk]*ff[nj]*wei;
		}
	}
	for(nj=0; nj<n6; nj++){
		f6[nj]+=0.5*ff[nj]*wei;
	}
}
#pragma endregion Functions

void calc_ext_ss(tensor *sss, tensor *sse, double **phir, double **phim, double **lvr0, double **lvm3)
{
	int ii, jj;
	int kk, ll;
	int mm=8, nn=3;
	int cnt;
	
	double wei;
	double dltc[289]; //0.5*(mm+1)*(mm+2)
	double ff[6];
	double a6[6*6],aa6[6*6],bx6[6],by6[6],c6[6],f6[6],a3[3*3],aa3[3*3],bx3[3],by3[3],c3[3],f3[3];
	int ipv[6];
	double ans[2];
	
	calc_dltc_ss(mm, dltc);
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj, kk, ll, cnt, wei)  \
	firstprivate(ff, a6, aa6, bx6, by6, c6, f6) \
	firstprivate(a3, aa3, bx3, by3, c3, f3, ipv, ans) \
	shared(para, phir, phim, lvr0, lvm3, sss, sse, mm, nn, dltc) \
	schedule(dynamic, 4)
	#endif
	for(jj=0; jj<para.ny+3; jj++){
	for(ii=0; ii<para.nx+3; ii++){
		
		if((fabs(lvr0[jj][ii]) > nn + 0.5
		||      (phir[jj][ii])  < 1.0e-2)
		&& (fabs(lvm3[jj][ii]) > nn + 0.5
		||      (phim[jj][ii])  < 1.0e-2)){
			sse->xx[jj][ii] = sss->xx[jj][ii];
			sse->yy[jj][ii] = sss->yy[jj][ii];
		}
		else if(fabs(lvr0[jj][ii]) > nn + 0.5
		||      (phir[jj][ii])  < 1.0e-2){
			
			cnt = 0;
			init_mlsmt_ss(a6, bx6, by6, f6);
			
			for(ll=-mm; ll<=mm; ll++){
			for(kk=-mm; kk<=mm; kk++){
				if(ii+kk>=2 && ii+kk<para.nx+2
				&& jj+ll>=2 && jj+ll<para.ny+2){
					
					//wei = calc_wei_ss(
					//	(double)mm,
					//	sqrt(ll*ll+kk*kk), 
					//	phim[jj+ll][ii+kk]);
					if(phim[jj+ll][ii+kk]>1.0e-2){wei=0.0;}
					else{
						wei=dltc[(2*mm+1)*(ll+mm)+kk+mm];
						if(wei > 1.0e-2){
							cnt++;
							calc_basis_ss(kk, ll, ff);
							calc_mlsmt_ss(ii, jj, kk, ll, wei, 
								ff, a6, bx6, by6, f6, sss, 11);
						}
					}
				}
			}
			}
			
			calc_dgesv_ss(a6, aa6, bx6, by6, c6, f6, a3, aa3, bx3, by3, c3, f3, 
						ipv, cnt, sss->xx[jj][ii], sss->yy[jj][ii], 11, ans);
			
			sse->xx[jj][ii] = ans[0];
			sse->yy[jj][ii] = ans[1];
		}
		else{
			
			cnt = 0;
			init_mlsmt_ss(a6, bx6, by6, f6);
			
			for(ll=-mm; ll<=mm; ll++){
			for(kk=-mm; kk<=mm; kk++){
				if(ii+kk>=2 && ii+kk<para.nx+2
				&& jj+ll>=2 && jj+ll<para.ny+2){
					
					if(phir[jj+ll][ii+kk]>1.0e-2){wei=0.0;}
					else{
						wei=dltc[(2*mm+1)*(ll+mm)+kk+mm];
						if(wei > 1.0e-2){
							cnt++;
							calc_basis_ss(kk, ll, ff);
							calc_mlsmt_ss(ii, jj, kk, ll, wei, 
								ff, a6, bx6, by6, f6, sss, 11);
						}
					}
				}
			}
			}
			
			calc_dgesv_ss(a6, aa6, bx6, by6, c6, f6, a3, aa3, bx3, by3, c3, f3, 
						ipv, cnt, sss->xx[jj][ii], sss->yy[jj][ii], 11, ans);
			
			sse->xx[jj][ii] = ans[0];
			sse->yy[jj][ii] = ans[1];
		}
	}
	}
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj, kk, ll, cnt, wei)  \
	firstprivate(ff, a6, aa6, bx6, by6, c6, f6) \
	firstprivate(a3, aa3, bx3, by3, c3, f3, ipv, ans) \
	shared(para, phir, phim, lvr0, lvm3, sss, sse, mm, nn, dltc) \
	schedule(dynamic, 4)
	#endif
	for(jj=0; jj<para.ny+3; jj++){
	for(ii=0; ii<para.nx+3; ii++){
		
		if((fabs(0.25*(lvr0[jj][ii] + lvr0[jj][ii+1] + lvr0[jj+1][ii] + lvr0[jj+1][ii+1])) > nn + 0.5
		||      0.25*(phir[jj][ii] + phir[jj][ii+1] + phir[jj+1][ii] + phir[jj+1][ii+1])  < 1.0e-2)
		&& (fabs(0.25*(lvm3[jj][ii] + lvm3[jj][ii+1] + lvm3[jj+1][ii] + lvm3[jj+1][ii+1])) > nn + 0.5
		||      0.25*(phim[jj][ii] + phim[jj][ii+1] + phim[jj+1][ii] + phim[jj+1][ii+1])  < 1.0e-2)){
			sse->xy[jj][ii] = sss->xy[jj][ii];
			sse->yx[jj][ii] = sss->yx[jj][ii];
		}
		else if(fabs(0.25*(lvr0[jj][ii] + lvr0[jj][ii+1] + lvr0[jj+1][ii] + lvr0[jj+1][ii+1])) > nn + 0.5
		||      0.25*(phir[jj][ii] + phir[jj][ii+1] + phir[jj+1][ii] + phir[jj+1][ii+1])  < 1.0e-2){
			
			cnt = 0;
			init_mlsmt_ss(a6, bx6, by6, f6);
			
			for(ll=-mm; ll<=mm; ll++){
			for(kk=-mm; kk<=mm; kk++){
				if(ii+kk>=2 && ii+kk<para.nx+2
				&& jj+ll>=2 && jj+ll<para.ny+2){
					if(0.25*(phim[jj+ll][ii+kk] + phim[jj+ll][ii+kk+1]
							+ phim[jj+ll+1][ii+kk] + phim[jj+ll+1][ii+kk+1])>1.0e-2){wei=0.0;}
					else{
						wei=dltc[(2*mm+1)*(ll+mm)+kk+mm];
						if(wei > 1.0e-2){
							cnt++;
							calc_basis_ss(kk, ll, ff);
							calc_mlsmt_ss(ii, jj, kk, ll, wei, 
								ff, a6, bx6, by6, f6, sss, 12);
						}
					}
				}
			}
			}
			
			calc_dgesv_ss(a6, aa6, bx6, by6, c6, f6, a3, aa3, bx3, by3, c3, f3, 
						ipv, cnt, sss->xy[jj][ii], sss->yx[jj][ii], 12, ans);
			
			sse->xy[jj][ii] = ans[0];
			sse->yx[jj][ii] = ans[1];
		}
		else{
			
			cnt = 0;
			init_mlsmt_ss(a6, bx6, by6, f6);
			
			for(ll=-mm; ll<=mm; ll++){
			for(kk=-mm; kk<=mm; kk++){
				if(ii+kk>=2 && ii+kk<para.nx+2
				&& jj+ll>=2 && jj+ll<para.ny+2){
					
					if(0.25*(phir[jj+ll][ii+kk] + phir[jj+ll][ii+kk+1]
							+ phir[jj+ll+1][ii+kk] + phir[jj+ll+1][ii+kk+1])>1.0e-2){wei=0.0;}
					else{
						wei=dltc[(2*mm+1)*(ll+mm)+kk+mm];
						if(wei > 1.0e-2){
							cnt++;
							calc_basis_ss(kk, ll, ff);
							calc_mlsmt_ss(ii, jj, kk, ll, wei, 
								ff, a6, bx6, by6, f6, sss, 12);
						}
					}
				}
			}
			}
			
			calc_dgesv_ss(a6, aa6, bx6, by6, c6, f6, a3, aa3, bx3, by3, c3, f3, 
						ipv, cnt, sss->xy[jj][ii], sss->yx[jj][ii], 12, ans);
			
			sse->xy[jj][ii] = ans[0];
			sse->yx[jj][ii] = ans[1];
		}
	}
	}
}

/* static void calc_dgesv_ss(double *a13, double *b13, double *a7, double *b7, 
						  double *a6, double *b6, double *a3, double *b3,
						  int *ipv, int cnt, double val1, double val2, int pp, double *ans)
{
	int ni, nj;
	int n1=1, n3=3, n6=6, n7=7, n12=12, n13=13;
	int info;
	
	if(cnt>=7){
		if(pp==11||pp==22){
			dgesv(&n13, &n1, a13, &n13, ipv, b13, &n13, &info);
			
			ans[0] = b13[0];
			ans[1] = b13[6];
		}else if(pp==12||pp==21){
			dgesv(&n6, &n1, a6, &n6, ipv, b6, &n6, &info);
			ans[0] = b6[0];
			ans[1] = b6[0];
		}
	}else if(cnt>=4){
		if(pp==11||pp==22){
			for(nj=0; nj<n3; nj++){
			for(ni=0; ni<n3; ni++){
				a7[n7*    nj  +     ni ] = a13[n13*    nj  +     ni ];
				a7[n7*    nj  + (n3+ni)] = a13[n13*    nj  + (n6+ni)];
				a7[n7*(n3+nj) +     ni ] = a13[n13*(n6+nj) +     ni ];
				a7[n7*(n3+nj) + (n3+ni)] = a13[n13*(n6+nj) + (n6+ni)];
			}
			}
			for(nj=0; nj<n3; nj++){
				a7[n7*    nj  +     n6 ] = a13[n13*    nj  +    n12 ];
				a7[n7*(n3+nj) +     n6 ] = a13[n13*(n6+nj) +    n12 ];
			}
			for(ni=0; ni<n3; ni++){
				a7[n7*    n6  +     ni ] = a13[n13*   n12  +     ni ];
				a7[n7*    n6  + (n3+ni)] = a13[n13*   n12  + (n6+ni)];
			}
			a7[n7*n7-1]=0.0;
			for(nj=0; nj<n3; nj++){
				b7[   nj] = b13[   nj];
				b7[n3+nj] = b13[n6+nj];
			}
			b7[n7-1]=0.0;
			dgesv(&n7, &n1, a7, &n7, ipv, b7, &n7, &info);
			
			ans[0] = b7[0];
			ans[1] = b7[3];
		}else if(pp==12||pp==21){
			for(nj=0; nj<n3; nj++){
			for(ni=0; ni<n3; ni++){
				a3[n3*    nj  +     ni ] = a6[n6*    nj  +     ni ];
			}
			}
			for(nj=0; nj<n3; nj++){
				b3[   nj] = b6[   nj];
			}
			dgesv(&n3, &n1, a3, &n3, ipv, b3, &n3, &info);
			ans[0] = b3[0];
			ans[1] = b3[0];
		}
	}else{
		ans[0] = val1;
		ans[1] = val2;
	}
}

static void init_mlsmt(double *aa, double *bb, int nn)
{
	int ii;

	for(ii=0; ii<nn*nn; ii++)  	aa[ii] = 0.0;
	for(ii=0; ii<nn   ; ii++)	bb[ii] = 0.0;
}

static void calc_mlsmt(int ii, int jj, int kk, int ll, double wei,
				double *ff, double *a13, double *b13, double *a6, double *b6,
				mat *sss, int pp)
{
	int ni, nj;
	int n6=6, n12=12, n13=13;
	
	if(pp==11||pp==22){
		for(nj=0; nj<n6; nj++){
		for(ni=0; ni<n6; ni++){
			a13[n13*    nj +    ni ] += ff[nj]*ff[ni]*wei;
			a13[n13*(n6+nj)+(n6+ni)] += ff[nj]*ff[ni]*wei;
		}
		}
		for(nj=0; nj<n6; nj++){
			b13[   nj] += sss->xx[jj+ll][ii+kk]*ff[nj]*wei;
			b13[n6+nj] += sss->yy[jj+ll][ii+kk]*ff[nj]*wei;
		}
		for(nj=0; nj<n6; nj++){
			a13[n13*    nj +n12] += 0.5*ff[nj]*wei;
			a13[n13*(n6+nj)+n12] += 0.5*ff[nj]*wei;
		}
		for(ni=0; ni<n6; ni++){
			a13[n13*n12+   ni] += 0.5*ff[ni]*wei;
			a13[n13*n12+n6+ni] += 0.5*ff[ni]*wei;
		}
	}else if(pp==12||pp==21){
		for(nj=0; nj<n6; nj++){
		for(ni=0; ni<n6; ni++){
			a6[n6*    nj +    ni ] += ff[nj]*ff[ni]*wei;
		}
		}
		for(nj=0; nj<n6; nj++){
			b6[nj] += sss->xy[jj+ll][ii+kk]*ff[nj]*wei;
		}
	}
}

void calc_ext_ss(mat *sss, mat *ess, double **phir, double **phim, double **lvr0, double **lvm3)
{
	int ii, jj;
	int kk, ll;
	int mm=8, nn=3;
	int cnt;
	
	double wei;
	double ff[6];
	double a13[13*13],b13[13],a7[7*7],b7[7],a6[6*6],b6[6],a3[3*3],b3[3];
	int ipv[13];
	double ans[2];
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj, kk, ll, cnt, wei)  \
	firstprivate(ff, a13, b13, a7, b7) \
	firstprivate(a6, b6, a3, b3, ipv, ans) \
	shared(para, phir, phim, lvr0, lvm3, sss, ess, mm, nn) \
	schedule(dynamic, 4)
	#endif
	for(jj=0; jj<para.ny+3; jj++){
	for(ii=0; ii<para.nx+3; ii++){
		
		if((fabs(lvr0[jj][ii]) > nn + 0.5
		||      (phir[jj][ii])  < 1.0e-2)
		&& (fabs(lvm3[jj][ii]) > nn + 0.5
		||      (phim[jj][ii])  < 1.0e-2)){
			ess->xx[jj][ii] = sss->xx[jj][ii];
			ess->yy[jj][ii] = sss->yy[jj][ii];
		}
		else if(fabs(lvr0[jj][ii]) > nn + 0.5
		||      (phir[jj][ii])  < 1.0e-2){
			
			cnt = 0;
			init_mlsmt(a13, b13, 13);
			
			for(ll=-mm; ll<=mm; ll++){
			for(kk=-mm; kk<=mm; kk++){
				if(ii+kk>=2 && ii+kk<para.nx+2
				&& jj+ll>=2 && jj+ll<para.ny+2){
					
					wei = calc_wei(
						(double)mm,
						sqrt(ll*ll+kk*kk), 
						phim[jj+ll][ii+kk]);
					
					if(wei > 1.0e-2){
						cnt++;
						calc_basis(kk, ll, ff);
						calc_mlsmt(ii, jj, kk, ll, wei, 
							ff, a13, b13, a6, b6, sss, 11);
					}
				}
			}
			}
			
			calc_dgesv_ss(a13, b13, a7, b7, a6, b6, a3, b3,
						ipv, cnt, sss->xx[jj][ii], sss->yy[jj][ii], 11, ans);
			
			ess->xx[jj][ii] = ans[0];
			ess->yy[jj][ii] = ans[1];
		}
		else{
			
			cnt = 0;
			init_mlsmt(a13, b13, 13);
			
			for(ll=-mm; ll<=mm; ll++){
			for(kk=-mm; kk<=mm; kk++){
				if(ii+kk>=2 && ii+kk<para.nx+2
				&& jj+ll>=2 && jj+ll<para.ny+2){
					
					wei = calc_wei(
						(double)mm,
						sqrt(ll*ll+kk*kk), 
						phir[jj+ll][ii+kk]);
					
					if(wei > 1.0e-2){
						cnt++;
						calc_basis(kk, ll, ff);
						calc_mlsmt(ii, jj, kk, ll, wei, 
							ff, a13, b13, a6, b6, sss, 11);
					}
				}
			}
			}
			
			calc_dgesv_ss(a13, b13, a7, b7, a6, b6, a3, b3,
						ipv, cnt, sss->xx[jj][ii], sss->yy[jj][ii], 11, ans);
			
			ess->xx[jj][ii] = ans[0];
			ess->yy[jj][ii] = ans[1];
		}
	}
	}
	
	#ifdef _OPENMP
	#pragma omp parallel for \
	default(none) \
	private(ii, jj, kk, ll, cnt, wei)  \
	firstprivate(ff, a13, b13, a7, b7) \
	firstprivate(a6, b6, a3, b3, ipv, ans) \
	shared(para, phir, phim, lvr0, lvm3, sss, ess, mm, nn) \
	schedule(dynamic, 4)
	#endif
	for(jj=0; jj<para.ny+3; jj++){
	for(ii=0; ii<para.nx+3; ii++){
		
		if((fabs(0.25*(lvr0[jj][ii] + lvr0[jj][ii+1] + lvr0[jj+1][ii] + lvr0[jj+1][ii+1])) > nn + 0.5
		||      0.25*(phir[jj][ii] + phir[jj][ii+1] + phir[jj+1][ii] + phir[jj+1][ii+1])  < 1.0e-2)
		&& (fabs(0.25*(lvm3[jj][ii] + lvm3[jj][ii+1] + lvm3[jj+1][ii] + lvm3[jj+1][ii+1])) > nn + 0.5
		||      0.25*(phim[jj][ii] + phim[jj][ii+1] + phim[jj+1][ii] + phim[jj+1][ii+1])  < 1.0e-2)){
			ess->xy[jj][ii] = sss->xy[jj][ii];
			ess->yx[jj][ii] = sss->yx[jj][ii];
		}
		else if(fabs(0.25*(lvr0[jj][ii] + lvr0[jj][ii+1] + lvr0[jj+1][ii] + lvr0[jj+1][ii+1])) > nn + 0.5
		||      0.25*(phir[jj][ii] + phir[jj][ii+1] + phir[jj+1][ii] + phir[jj+1][ii+1])  < 1.0e-2){
			
			cnt = 0;
			init_mlsmt(a6, b6, 6);
			
			for(ll=-mm; ll<=mm; ll++){
			for(kk=-mm; kk<=mm; kk++){
				if(ii+kk>=2 && ii+kk<para.nx+2
				&& jj+ll>=2 && jj+ll<para.ny+2){
					
					wei = calc_wei(
						(double)mm,
						sqrt(ll*ll+kk*kk), 
						0.25*(phim[jj+ll][ii+kk] + phim[jj+ll][ii+kk+1]
							+ phim[jj+ll+1][ii+kk] + phim[jj+ll+1][ii+kk+1]));
					
					if(wei > 1.0e-2){
						cnt++;
						calc_basis(kk, ll, ff);
						calc_mlsmt(ii, jj, kk, ll, wei, 
							ff, a13, b13, a6, b6, sss, 12);
					}
				}
			}
			}
			
			calc_dgesv_ss(a13, b13, a7, b7, a6, b6, a3, b3,
						ipv, cnt, sss->xy[jj][ii], sss->yx[jj][ii], 12, ans);
			
			ess->xy[jj][ii] = ans[0];
			ess->yx[jj][ii] = ans[1];
		}
		else{
			
			cnt = 0;
			init_mlsmt(a6, b6, 6);
			
			for(ll=-mm; ll<=mm; ll++){
			for(kk=-mm; kk<=mm; kk++){
				if(ii+kk>=2 && ii+kk<para.nx+2
				&& jj+ll>=2 && jj+ll<para.ny+2){
					
					wei = calc_wei(
						(double)mm,
						sqrt(ll*ll+kk*kk), 
						0.25*(phir[jj+ll][ii+kk] + phir[jj+ll][ii+kk+1]
							+ phir[jj+ll+1][ii+kk] + phir[jj+ll+1][ii+kk+1]));
					
					if(wei > 1.0e-2){
						cnt++;
						calc_basis(kk, ll, ff);
						calc_mlsmt(ii, jj, kk, ll, wei, 
							ff, a13, b13, a6, b6, sss, 12);
					}
				}
			}
			}
			
			calc_dgesv_ss(a13, b13, a7, b7, a6, b6, a3, b3,
						ipv, cnt, sss->xy[jj][ii], sss->yx[jj][ii], 12, ans);
			
			ess->xy[jj][ii] = ans[0];
			ess->yx[jj][ii] = ans[1];
		}
	}
	}
} */