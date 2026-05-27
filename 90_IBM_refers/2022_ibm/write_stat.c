void write_stat(char File[], double **data)
{
	FILE *fp;
	int jj;

	
	if((fp=fopen(File, "w")) == NULL) {
		printf("ERROR; can not open %s\n", File);
		exit(1);
	}
	printf("  writng: %s\n",File);
	
	fprintf(fp,"#datanum, %d\n", (int)(para.cT/para.dT/st_num+1));
	fprintf(fp,"#tt[s], div_L2[1/s], div_Linf[1/s], ");
	fprintf(fp,"Edkdt[kg/m/s^3], Edis[kg/m/s^3], ESUwall[kg/m/s^3], Eex[kg/m/s^3], ");
	fprintf(fp,"Eall[kg/m/s^3], ");
	fprintf(fp,"aa[-], ax[-], ay[-], ");
	fprintf(fp,"aa/ana[-], ax/ana[-], ay/ana[-]\n");
	
	for (jj=0; jj<para.cT/para.dT/st_num+1; jj++){
		
		fprintf(fp, "%7.7lf, ", jj*st_num*para.dT);
		fprintf(fp, "%7.7le, ", data[jj][0]);
		fprintf(fp, "%7.7le, ", data[jj][1]);
		
		fprintf(fp, "%7.7le, ",-data[jj][2]);
		fprintf(fp, "%7.7le, ", data[jj][3]);
		fprintf(fp, "%7.7le, ", data[jj][4]);
		fprintf(fp, "%7.7le, ", data[jj][5]);
		
		fprintf(fp, "%7.7le, ",-data[jj][2]
							   +data[jj][3]
							   +data[jj][4]
							   +data[jj][5]);
							   
		fprintf(fp, "%7.7le, ", data[jj][6]);
		fprintf(fp, "%7.7le, ", data[jj][7]);
		fprintf(fp, "%7.7le, ", data[jj][8]);
							   
		fprintf(fp, "%7.7le, ", data[jj][ 9]);
		fprintf(fp, "%7.7le, ", data[jj][10]);
		fprintf(fp, "%7.7le, ", data[jj][11]);
		
		fprintf(fp, "\n");
	}
	

	fclose(fp);
	
}

