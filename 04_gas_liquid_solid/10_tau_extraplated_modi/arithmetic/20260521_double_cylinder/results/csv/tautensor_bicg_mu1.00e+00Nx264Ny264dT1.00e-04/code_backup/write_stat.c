#define BUD_BASE 17
#define BUD_NCOL 39

void write_stat(char File[], double **data)
{
	FILE *fp;
	int jj,kk,count;
	int ncol;

	ncol = 19 + BUD_NCOL*para.np + 6*para.count;

	if((fp=fopen(File, "w")) == NULL) {
		printf("ERROR; can not open %s\n", File);
		exit(1);
	}
	printf("  writing: %s\n",File);
	
	fprintf(fp,"#datanum, %d\n#", (int)(para.cT/para.dT/st_num+1));
	for (jj=0; jj<100; jj++) fprintf(fp,"%15d,",jj+1);
	fprintf(fp,"\n");
	fprintf(fp,"#        tt[s],    div_L2[1/s],  div_Linf[1/s],");
	fprintf(fp,"Edkdt[kg/m/s^3], Edis[kg/m/s^3], ESUw[kg/m/s^3], Eext[kg/m/s^3],");
	fprintf(fp," Egrv[kg/m/s^3], Esft[kg/m/s^3], Estp[kg/m/s^3],");
	fprintf(fp," Eall[kg/m/s^3],");
	fprintf(fp,"    fxp[kg/s^2],    fyp[kg/s^2],");
	fprintf(fp,"    fxv[kg/s^2],    fyv[kg/s^2],");
	fprintf(fp,"  Eep[kg/m/s^3],  Eev[kg/m/s^3],");
	fprintf(fp,"        phim[-],        phif[-],");
	for(kk=0; kk<para.np; kk++){
		fprintf(fp,"       p%d_xx[m],       p%d_yy[m],",kk , kk);	// 20 21
		fprintf(fp,"     p%d_vx[m/s],     p%d_vy[m/s],",kk , kk);	// 22 23
		fprintf(fp,"      p%d_th3[-],      p%d_og3[-],",kk , kk);	// 32 33
		fprintf(fp," p%d_ffx[kg/s^2], p%d_ffy[kg/s^2],",kk , kk);	// 24 25
		fprintf(fp," p%d_pfx[kg/s^2], p%d_pfy[kg/s^2],",kk , kk);	// 26 27
		fprintf(fp," p%d_vfx[kg/s^2], p%d_vfy[kg/s^2],",kk , kk);	// 28 29
		fprintf(fp," p%d_cfx[kg/s^2], p%d_cfy[kg/s^2],",kk , kk);	// 30 31
		fprintf(fp,"    p%d_sf3_x[-],    p%d_sf3_y[-],",kk , kk);   // 34 35
		fprintf(fp,"      p%d_fm3[-],      p%d_pm3[-],",kk , kk);	// 36 37
		fprintf(fp,"      p%d_vm3[-],      p%d_cm3[-],",kk , kk);	// 38 39
		fprintf(fp,"      p%d_sm3[-],", kk);	                    // 40

		fprintf(fp," p%d_pf_ue_x[kg/s^2], p%d_pf_ue_y[kg/s^2],",kk,kk);
		fprintf(fp," p%d_vf_ue_x[kg/s^2], p%d_vf_ue_y[kg/s^2],",kk,kk);
		fprintf(fp,"      p%d_pm_ue[-],      p%d_vm_ue[-],",kk,kk);

		fprintf(fp," p%d_pf_sse_x[kg/s^2], p%d_pf_sse_y[kg/s^2],",kk,kk);
		fprintf(fp," p%d_vf_sse_x[kg/s^2], p%d_vf_sse_y[kg/s^2],",kk,kk);
		fprintf(fp,"      p%d_pm_sse[-],      p%d_vm_sse[-],",kk,kk);

		fprintf(fp," p%d_pf_taue_x[kg/s^2], p%d_pf_taue_y[kg/s^2],",kk,kk);
		fprintf(fp," p%d_vf_taue_x[kg/s^2], p%d_vf_taue_y[kg/s^2],",kk,kk);
		fprintf(fp,"      p%d_pm_taue[-],      p%d_vm_taue[-],",kk,kk);

	}
	for(count=0; count<para.count; count++){
		fprintf(fp,"    C%d_cpx_x[-],    C%d_cpx_y[-],",count , count);	
		fprintf(fp,"    C%d_rnt_x[-],    C%d_rnt_y[-],",count , count);
		fprintf(fp,"    C%d_stp_x[-],    C%d_stp_y[-],",count , count);
	}
	fprintf(fp,"\n");
	
	for (jj=0; jj<para.cT*para.idT/st_num+1; jj++){
		
		fprintf(fp, "% 8.7le, ", jj*st_num*para.dT);//  1
		fprintf(fp, "% 8.7le, ", data[jj][0]);		//  2
		fprintf(fp, "% 8.7le, ", data[jj][1]);		//  3
		fprintf(fp, "% 8.7le, ",-data[jj][2]);		//  4
		fprintf(fp, "% 8.7le, ", data[jj][3]);		//  5
		fprintf(fp, "% 8.7le, ", data[jj][4]);		//  6
		fprintf(fp, "% 8.7le, ", data[jj][5]);		//  7
		fprintf(fp, "% 8.7le, ", data[jj][6]);		//  8
		fprintf(fp, "% 8.7le, ", data[jj][7]);		//  9
		fprintf(fp, "% 8.7le, ", data[jj][8]);		//  10
		
		fprintf(fp, "% 8.7le, ",-data[jj][2]
								+data[jj][3]
								+data[jj][4]
								+data[jj][5]
								+data[jj][6]
								+data[jj][7]
								+data[jj][8]);		// 11
		
		fprintf(fp, "% 8.7le, ", data[jj][ 9]);		// 12
		fprintf(fp, "% 8.7le, ", data[jj][10]);		// 13
		
		fprintf(fp, "% 8.7le, ", data[jj][11]);		// 14
		fprintf(fp, "% 8.7le, ", data[jj][12]);		// 15
		
		fprintf(fp, "% 8.7le, ", data[jj][13]);		// 16
		fprintf(fp, "% 8.7le, ", data[jj][14]);		// 17
		
		fprintf(fp, "% 8.7le, ", data[jj][15]);		// 18
		fprintf(fp, "% 8.7le, ", data[jj][16]);		// 19
		
		for(kk=0; kk<para.np; kk++){

			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk +  0]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk +  1]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk +  2]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk +  3]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk +  4]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk +  5]);

			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk +  6]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk +  7]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk +  8]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk +  9]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 10]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 11]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 12]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 13]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 14]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 15]);

			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 16]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 17]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 18]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 19]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 20]);

			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 21]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 22]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 23]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 24]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 25]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 26]);

			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 27]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 28]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 29]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 30]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 31]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 32]);

			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 33]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 34]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 35]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 36]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 37]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*kk + 38]);
		}
		for(count=0; count<para.count; count++){
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*para.np + 6*count + 0]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*para.np + 6*count + 1]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*para.np + 6*count + 2]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*para.np + 6*count + 3]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*para.np + 6*count + 4]);
			fprintf(fp, "% 8.7le, ", data[jj][BUD_BASE + BUD_NCOL*para.np + 6*count + 5]);
		}	
		fprintf(fp, "\n");
	}
	

	fclose(fp);
	
}

