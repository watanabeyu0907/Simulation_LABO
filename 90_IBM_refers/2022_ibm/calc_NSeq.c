extern void calc_NSeq1_xx(coord **, coord **, double **, coord **);
extern void calc_NSeq1_yy(coord **, coord **, double **, coord **);
extern void calc_NSeq2_xx(coord **, coord **, coord **, int, double *);
extern void calc_NSeq2_yy(coord **, coord **, coord **, int, double *);
extern void boundary_uu(coord **);

void calc_NSeq(coord **uu1, coord **uu2, coord **uu3, double **ppp, coord **adv)
{
	int ii, jj;
	double sum;
	
	ii=0;
	sum=1;
	
	calc_NSeq1_xx(uu1, uu2, ppp, adv);
	calc_NSeq1_yy(uu1, uu2, ppp, adv);
	
	while (sum>para.Ep && ii < 100){
		sum=0;
		
		// 4-color SOR
		for(jj=0; jj<4; jj++){
			calc_NSeq2_xx(uu2, uu3, adv, jj, &sum);
			calc_NSeq2_yy(uu2, uu3, adv, jj, &sum);
			boundary_uu (uu3);
		}
		
		sum=sqrt(sum/(double)(para.nx*para.ny));
		
		if(ii==0) sum=1;
		ii++;
	}
	// printf("iiNS = %d\n", ii);
	
}

