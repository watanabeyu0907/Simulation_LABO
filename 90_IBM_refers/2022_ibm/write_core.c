void write_cph(char File[], char Dir[], coord **uu, double **pp, double **dd, double **aa, coord **ax)
{
	FILE *fp;
	char sys[256];
	int ii, jj;
	
	double posx, posy;
	double velx, vely;
	double pres;
	double div;
	double frac;
	
	
	if((fp=fopen(File, "w")) == NULL) {
		printf("ERROR; can not open %s\n", File);
		exit(1);
	}
	printf("  writng: %s\n",File);
	
	fprintf(fp,"#dataformat, 5\n" );
	fprintf(fp,"#,%d, %d\n", para.nx, para.ny);
	fprintf(fp,"#xx[m], yy[m], zz[m], uu[m/s], vv[m/s], ww[m/s],");
	fprintf(fp,"pp[m/s^2], div[1/s], frac[-], frac[-], frac[-]\n");
	
	for (jj=0; jj<para.ny+3; jj++){
		for (ii=0; ii<para.nx+3; ii++){
			
			posx = para.dx*(ii-1);
			posy = para.dy*(jj-1);
			velx = +0.50*uu[jj  ][ii  ].xx
				   +0.50*uu[jj+1][ii  ].xx;
			vely = +0.50*uu[jj  ][ii  ].yy
				   +0.50*uu[jj  ][ii+1].yy;
				   
			pres = +0.25*pp[jj  ][ii  ]
				   +0.25*pp[jj  ][ii+1]
				   +0.25*pp[jj+1][ii  ]
				   +0.25*pp[jj+1][ii+1];
				   
			frac = +0.25*aa[jj  ][ii  ]
				   +0.25*aa[jj  ][ii+1]
				   +0.25*aa[jj+1][ii  ]
				   +0.25*aa[jj+1][ii+1];
			
			div  = +0.25*dd[jj  ][ii  ]*para.dT
				   +0.25*dd[jj  ][ii+1]*para.dT
				   +0.25*dd[jj+1][ii  ]*para.dT
				   +0.25*dd[jj+1][ii+1]*para.dT;
				   
			// if(ii==0 || ii==para.nx+2 || jj==0 || jj==para.ny+2){
				// div = 0.0;
			// }
			// else{
				// div = +0.5*uu[jj+1][ii+1].xx
					  // +0.5*uu[jj  ][ii+1].xx
					  // -0.5*uu[jj+1][ii-1].xx
					  // -0.5*uu[jj  ][ii-1].xx
					  // +0.5*uu[jj+1][ii  ].yy
					  // +0.5*uu[jj+1][ii+1].yy
					  // -0.5*uu[jj-1][ii  ].yy
					  // -0.5*uu[jj-1][ii+1].yy;
			// }
									
			
			fprintf(fp, "%7.7lf, ", posx);
			fprintf(fp, "%7.7lf, ", posy);
			fprintf(fp, "0, ");
			fprintf(fp, "%7.7lf, ", velx);
			fprintf(fp, "%7.7lf, ", vely);
			fprintf(fp, "0, ");
			fprintf(fp, "%7.7lf, ", pres);
			fprintf(fp, "%7.7le, ", div);
			fprintf(fp, "%7.7lf, ", frac);
			fprintf(fp, "%7.7lf, ", 0.5*ax[jj  ][ii  ].xx+0.5*ax[jj+1][ii  ].xx);
			fprintf(fp, "%7.7lf, ", 0.5*ax[jj  ][ii  ].yy+0.5*ax[jj  ][ii+1].yy);
			fprintf(fp, "\n");
		}
	fprintf(fp, "\n");
	}
	

	fclose(fp);
	
	sprintf(sys,"mv %s %s\n",File, Dir);
	system(sys);
}

void write_dph(char File[], char Dir[], dem_fnc *dm, coord *yy, coord *vv, double *tt)
{
	FILE *fp;
	char sys[256];
	int kk;
	
	
	if((fp=fopen(File, "w")) == NULL) {
		printf("ERROR; can not open %s\n", File);
		exit(1);
	}
	printf("  writng: %s\n",File);
	
	fprintf(fp,"#dataformat, 5\n" );
	fprintf(fp,"#,%d\n", para.np);
	fprintf(fp,"#xx[m], yy[m], zz[m], uu[m/s], vv[m/s], ww[m/s],");
	fprintf(fp,"theta[rad], dia[m]\n");
	
	for (kk=0; kk<para.np; kk++){					
		
		fprintf(fp, "%7.7lf, ", yy[kk].xx );
		fprintf(fp, "%7.7lf, ", yy[kk].yy );
		fprintf(fp, "0, ");
		fprintf(fp, "%7.7lf, ", vv[kk].xx );
		fprintf(fp, "%7.7lf, ", vv[kk].yy );
		fprintf(fp, "0, ");
		fprintf(fp, "%7.7le, ", tt[kk] );
		fprintf(fp, "%7.7le, ", dm[kk].dd );
		fprintf(fp, "\n");
	}
	

	fclose(fp);
	
	sprintf(sys,"mv %s %s\n",File, Dir);
	system(sys);
}

