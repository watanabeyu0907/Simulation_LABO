void write_stat(char File[], double **data)
{
	FILE *fp;
	int jj,kk,count;

	
	if((fp=fopen(File, "w")) == NULL) {
		printf("ERROR; can not open %s\n", File);
		exit(1);
	}
	printf("  writing: %s\n",File);
	
	fprintf(fp,"#datanum, %d\n", (int)(para.cT/para.dT/st_num+1));
	for (jj=0; jj<46; jj++) fprintf(fp,"%15d,",jj+1);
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
	}
	for(count=0; count<para.count; count++){
		fprintf(fp,"    C%d_cpx_x[-],    C%d_cpx_y[-],",count , count);	// 41 42
		fprintf(fp,"    C%d_rnt_x[-],    C%d_rnt_y[-],",count , count);	// 43 44
		fprintf(fp,"    C%d_stp_x[-],    C%d_stp_y[-],",count , count);	// 45 46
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
			fprintf(fp, "% 8.7le, ", data[jj][17+21*kk]);	// p_xx
			fprintf(fp, "% 8.7le, ", data[jj][18+21*kk]);	// p_yy
			fprintf(fp, "% 8.7le, ", data[jj][19+21*kk]);	// p_vx
			fprintf(fp, "% 8.7le, ", data[jj][20+21*kk]);	// p_vy

			fprintf(fp, "% 8.7le, ", data[jj][21+21*kk]);	// th3
			fprintf(fp, "% 8.7le, ", data[jj][22+21*kk]);	// og3

			fprintf(fp, "% 8.7le, ", data[jj][23+21*kk]);	// ff_x
			fprintf(fp, "% 8.7le, ", data[jj][24+21*kk]);	// ff_y


			fprintf(fp, "% 8.7le, ", data[jj][25+21*kk]);	// pf_x
			fprintf(fp, "% 8.7le, ", data[jj][26+21*kk]);	// pf_y

			fprintf(fp, "% 8.7le, ", data[jj][27+21*kk]);	// vf_x
			fprintf(fp, "% 8.7le, ", data[jj][28+21*kk]);	// vf_y

			fprintf(fp, "% 8.7le, ", data[jj][29+21*kk]);	// cf_x
			fprintf(fp, "% 8.7le, ", data[jj][30+21*kk]);	// cf_y
			fprintf(fp, "% 8.7le, ", data[jj][31+21*kk]);	// fm3
			fprintf(fp, "% 8.7le, ", data[jj][32+21*kk]);	// pm3
			fprintf(fp, "% 8.7le, ", data[jj][33+21*kk]);	// vm3
			fprintf(fp, "% 8.7le, ", data[jj][34+21*kk]);	// cm3

			fprintf(fp, "% 8.7le, ", data[jj][35+21*kk]);	// sf3_x
			fprintf(fp, "% 8.7le, ", data[jj][36+21*kk]);	// sf3_y
			fprintf(fp, "% 8.7le, ", data[jj][37+21*kk]);	// sm3
		}
		for(count=0; count<para.count; count++){
			fprintf(fp, "% 8.7le, ", data[jj][17+21*para.np+6*count]);		// 41
			fprintf(fp, "% 8.7le, ", data[jj][18+21*para.np+6*count]);		// 42
			fprintf(fp, "% 8.7le, ", data[jj][19+21*para.np+6*count]);		// 43
			fprintf(fp, "% 8.7le, ", data[jj][20+21*para.np+6*count]);		// 44
			fprintf(fp, "% 8.7le, ", data[jj][21+21*para.np+6*count]);		// 45
			fprintf(fp, "% 8.7le, ", data[jj][22+21*para.np+6*count]);		// 46
		}	
		fprintf(fp, "\n");
	}
	

	fclose(fp);
	
}

