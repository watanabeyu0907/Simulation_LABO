extern void write_cph(char *, char *, coord **, double **, double **, double **, coord **);
extern void write_dph(char *, char *, dem_fnc *, coord *, coord *, double *);
extern void monitr_aaa(int, double **, double **, coord **);
extern void monitr_div(int, double **, double **);
extern void monitr_bud(int, double **, coord **, coord **, coord **, coord **);
// extern void monitr_st1(int, double **, coord *);
// extern void monitr_st2(int, double **, coord *);
extern void write_stat(char *, double **data);
// extern void write_st_1(char *, char *, double **);
// extern void write_st_2(char *, char *, double **);

void write_data(char   fname[],
				double TT,     double **data,
				coord  **uu2,  coord  **uu3, 
				double **ppp,  double **div,
				double **aaa,  coord  **aax, coord  **vx2, coord  **vx3,
				dem_fnc *dem,
				coord   *yy3,  coord  *vv3,  double *th3)
{
	char out[256];
	char sys[256];
	int ii, num;
	
	// fps
	num=para.cT*fpsnum;
	
	
	for(ii=0; ii<=TT/para.cT*num; ii++){
		if( TT/para.cT*num-ii<para.dT/para.cT*num || 
			TT==para.cT){

			sprintf(out, "%s_%03ds_cph_%06d.csv", fname, (int)para.cT, ii);
			write_cph(out, fname, uu3, ppp, div, aaa, vx3);
			sprintf(out, "%s_%03ds_dph_%06d.csv", fname, (int)para.cT, ii);
			write_dph(out, fname, dem, yy3, vv3, th3);
		}
	}
	
	if(((int)(TT/para.dT+0.5))%st_num == 0){
		
		monitr_div((int)(TT/para.dT+0.5)/st_num, data, div);
		monitr_bud((int)(TT/para.dT+0.5)/st_num, data, uu2, uu3, vx2, vx3);
		monitr_aaa((int)(TT/para.dT+0.5)/st_num, data, aaa, aax);
		
		if(((int)(TT/para.dT+0.5))%(st_num*5) == 0
		|| TT == para.dT){
			
			sprintf(out, "%s_%03ds_stat.csv", fname, (int)para.cT);
			write_stat(out, data);
			sprintf(sys,"mv %s %s\n",out, fname);
			system(sys);
			
		}
	}
	
}

