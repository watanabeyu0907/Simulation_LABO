#pragma region extern
// extern void write_core(char *, char *, coord *, double **, double **, double **, double **, double **, double **, double **, coord *, coord *, double **, double **);
extern void monitr_phi(int, double **, double **, int);
extern void monitr_div(int, double **, double **);
// extern void monitr_bud(int, double **, coord *, coord *, double **, double **, double **, double **, double **, double **, double **, coord *, coord *, coord *, double);
extern void write_stat(char *, double **);
extern void calc_div(coord *, double **);
extern void calc_lvm3(double **, double **, double);
extern void calc_ext(coord *, coord *, double **, double **);

extern void write_core(char File[], char Dir[], coord *uu, double **pp, double **hr, double **hm, double **hf, double **ht, double **dl, double **lm, coord *eu, coord *st, double **sd, double **lf,  coord *vv,tensor *ss, tensor *tau, tensor *sse, tensor *taue, coord *afp, coord *afv, coord *afpe, coord *afve, double **amp, double **amv, double **ampe, double **amve, coord *rnf, coord *rns, coord *rnfc, coord *rnfa, coord *rnsc, coord *rnsa);
extern void monitr_bud(int, double **, coord *, coord *, double **, double **, double **, double **, double **, double **, double **, coord *, coord *, coord *, double, coord1 *, coord1 *, coord1 *, coord1 *, coord1 *, coord1 *, double *, double *, double *, double *, double *, double *, coord1 *, coord1 *, coord1 *, coord1 *, double *);
#pragma endregion extern

void write_data(char   File[], char   fname[], char   dname[],
				double TT,     double **data,
				coord   *uu2,  coord   *uu3, 
				double **ppp,  double **div,
				double **phir, double **phim, double **phif, double **phit2, double **phit3, 
				double **dlt, double **lvm3,
				coord   *vvv,  coord   *euu, coord *sft, double **sfd, double **lvf3,
				tensor *ss, tensor *tau, tensor *sse, tensor *taue, 
				coord *afp, coord *afv, coord *afpe, coord *afve,
				double **amp, double **amv, double **ampe, double **amve,
				coord1 *yy3, coord1 *vv3, double *th3, double *og3, 
				coord1 *ff3, coord1 *pf3, coord1 *vf3, coord1 *cf3, double *fm3, double *pm3, double *vm3, double *cm3,
				coord  *rnf, coord  *rns, coord *rnfc, coord *rnfa, coord *rnsc, coord *rnsa,
                coord1 *cpx, coord1 *rnt, coord1 *stp, coord1 *sf3, double *sm3
			)
{
	char out[256];
	char sys[256];
	int ii, num, flg;
	
	// fps
	num=para.cT*fpsnum;
	
	flg=0;
	for(ii=0; ii<=TT/para.cT*num; ii++){
		if(TT/para.cT*num-ii<para.dT/para.cT*num
		|| TT==para.cT){
			flg=1;
			calc_ext(uu3, euu, phim, lvm3);
			sprintf(out, "%s_%03ds_%06d.csv", fname, (int)para.cT, ii);

			write_core(out, dname, uu3, ppp, phir, phim, phif, phit3, dlt, lvm3, euu, sft, sfd, lvf3, vvv, ss, tau, sse, taue, afp, afv, afpe, afve, amp, amv, ampe, amve, 
				rnf, rns, rnfc, rnfa, rnsc, rnsa);
			printf("Write_Core time: %f,ii:%d\n",TT,ii);
			break;
		}
	}
	
	
	if(((int)(TT/para.dT+0.5))%st_num == 0){
		
		calc_div(uu3, div);
		if(flg==0){
			calc_ext(uu3, euu, phim, lvm3);
		}
		monitr_phi((int)(TT/para.dT+0.5)/st_num, data, phim, 0);
		monitr_phi((int)(TT/para.dT+0.5)/st_num, data, phif, 1);
		monitr_div((int)(TT/para.dT+0.5)/st_num, data, div);
		monitr_bud((int)(TT/para.dT+0.5)/st_num, data, uu2, uu3, ppp, 
		phir, phim, phit2, phit3, dlt, lvm3, vvv, euu, sft, para.og*TT,
							yy3, vv3, ff3, pf3, vf3, cf3, th3, og3, fm3, pm3, vm3, cm3, cpx, rnt, stp, sf3, sm3);
		
		if(((int)(TT/para.dT+0.5))%(st_num*5) == 0
		|| TT == para.dT){
			ii=((int)(TT/para.dT+0.5))/(st_num*5);
			
			sprintf(out, "%s_%03ds_stat.csv", fname, (int)para.cT);
			write_stat(out, data);
			printf("Write_stat_time: %f,ii:%d\n",TT,ii);
			printf("  yy3 xx: %3.6f,  yy3 yy: %3.6f, th3: %3.6f \n", yy3->xx[0], yy3->yy[0], th3[0]);
			printf("  vv3 xx: %3.6f,  vv3 yy: %3.6f, og3: %3.6f \n", vv3->xx[0], vv3->yy[0], og3[0]);
			printf("  ff3 xx: %3.6f,  ff3 yy: %3.6f, fm3: %3.6f \n", ff3->xx[0], ff3->yy[0], fm3[0]);
			printf("  cf3 xx: %3.6f,  cf3 yy: %3.6f, cm3: %3.6f \n", cf3->xx[0], cf3->yy[0], cm3[0]);				

			// sprintf(sys,"move %s %s\n",out, fname);
			sprintf(sys,"mv %s %s\n",out, dname);
			system(sys);
		}
	}
	
}

