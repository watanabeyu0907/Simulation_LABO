/*
この章では、セルの端点のデータを取るのではなく、セル中心の値を抽出する。
*/

void write_core(char File[], char Dir[], coord *uu, double **pp, double **hr, double **hm, 
	double **hf, double **ht, double **dl, double **lm, coord *eu, coord *st, double **sd, double **lf,  coord *vv,
	coord *rnf, coord *rns, coord *rnfc, coord *rnfa, coord *rnsc, coord *rnsa
)
{
	FILE *fp;
	char sys[256];
	int ii, jj;
	
	double posx, posy;
	double velx, vely;
	double extx, exty;
	double pres;
	double divu, dive;
	double rot;
	double phir, phim, phif, phit;
	double dlt, lvm, lvf;
	double sftx, sfty;
	double sfd;
	
	// new stat
	double vv_x, vv_y;
	
	
	if((fp=fopen(File, "w")) == NULL) {
		printf("ERROR; can not open %s\n", File);
		exit(1);
	}
	printf("  writng: %s\n",File);
	
	fprintf(fp,"#dataformat, 5\n" );
	fprintf(fp,"#,%d, %d\n", para.nx, para.ny);
	fprintf(fp,"#        xx[m],          yy[m], zz[m],");
	fprintf(fp,"        uu[m/s],        vv[m/s], ww[m/s],");
	fprintf(fp,"      pp[m/s^2],      divu[1/s],       omg[1/s],");
	fprintf(fp,"        phir[-],        phim[-],        phif[-],        phit[-],");
	fprintf(fp,"         lvm[-],         dlt[-],");
	fprintf(fp,"        eu[m/s],        ev[m/s],      dive[m/s],");
	fprintf(fp,"      sx[m/s^2],      sy[m/s^2],");
	fprintf(fp,"         sfd[-],         lvf[-],");
	fprintf(fp,"     vvv_x[m/s],     vvv_y[m/s],");
	fprintf(fp,"     grlvs_x[-],     grlvs_y[-],");
	fprintf(fp,"unit_grlvs_x[-],unit_grlvs_y[-],");
	fprintf(fp,"     grlvf_x[-],     grlvf_y[-],");
	fprintf(fp,"unit_grlvf_x[-],unit_grlvf_y[-],");

	// fprintf(fp,"unit_grlvt_x[-],unit_grlvt_y[-],");
	// fprintf(fp,"     stp_x[N/m],     stp_y[N/m],");

	fprintf(fp,"\n");
	
	for (jj=1; jj<para.ny+3; jj++){
		for (ii=1; ii<para.nx+3; ii++){
			
			posx = para.dx*(ii-1.5)-0.5*para.lx*para.nx/(double)(para.nx-0);
			posy = para.dy*(jj-1.5)-0.5*para.ly*para.ny/(double)(para.ny-0);
			
			velx = +0.50*uu->xx[jj  ][ii  ]
				   +0.50*uu->xx[jj  ][ii-1];
			vely = +0.50*uu->yy[jj  ][ii  ]
				   +0.50*uu->yy[jj-1][ii  ];
				   
			extx = +0.50*eu->xx[jj  ][ii  ]
				   +0.50*eu->xx[jj  ][ii-1];
			exty = +0.50*eu->yy[jj  ][ii  ]
				   +0.50*eu->yy[jj-1][ii  ];
				   
			sftx = +0.50*st->xx[jj  ][ii  ]
				   +0.50*st->xx[jj  ][ii-1];
			sfty = +0.50*st->yy[jj  ][ii  ]
				   +0.50*st->yy[jj+1][ii  ];
				   
			pres = +pp[jj  ][ii  ];
				   
			phir = +hr[jj  ][ii  ];
				   
			phim = +hm[jj  ][ii  ];
				   
			phif = +hf[jj  ][ii  ];
				   
			phit = +ht[jj  ][ii  ];
				   
			lvm  = +lm[jj  ][ii  ];
				   
			lvf  = +lf[jj  ][ii  ];
				   
			dlt  = +dl[jj  ][ii  ];
				   
			sfd  = +sd[jj  ][ii  ];

			if(ii==0 || ii==para.nx+3 || jj==0 || jj==para.ny+3){
				rot = 0.0;
				printf("write_core Error! : ii==0 || ii==para.nx+3 || jj==0 || jj==para.ny+3");
			}
			else{
				rot = -(-0.25*(uu->xx[jj  ][ii  ]+uu->xx[jj  ][ii-1]+uu->xx[jj-1][ii  ]+uu->xx[jj-1][ii-1])
					    +0.25*(uu->xx[jj+1][ii  ]+uu->xx[jj+1][ii-1]+uu->xx[jj  ][ii  ]+uu->xx[jj  ][ii-1]))*para.idy
					  +(-0.25*(uu->yy[jj  ][ii  ]+uu->yy[jj-1][ii  ]+uu->yy[jj  ][ii-1]+uu->yy[jj-1][ii-1])
					    +0.25*(uu->yy[jj  ][ii+1]+uu->yy[jj-1][ii+1]+uu->yy[jj  ][ii  ]+uu->yy[jj-1][ii  ]))*para.idx;

			//    下記表現でも可
			// rot = -0.25*(-uu->xx[jj-1][ii-1]
			// 				-uu->xx[jj-1][ii  ]
			// 				+uu->xx[jj+1][ii-1]
			// 				+uu->xx[jj+1][ii  ])*para.idy
			// 		 +0.25*(-uu->yy[jj-1][ii-1]
			// 				-uu->yy[jj  ][ii-1]
			// 				+uu->yy[jj-1][ii+1]
			// 				+uu->yy[jj  ][ii+1])*para.idx;
			}
			divu = +(uu->xx[jj  ][ii  ]-uu->xx[jj  ][ii-1])*para.idx
				   +(uu->yy[jj  ][ii  ]-uu->yy[jj-1][ii  ])*para.idy;
			dive = +(eu->xx[jj  ][ii  ]-eu->xx[jj  ][ii-1])*para.idx
				   +(eu->yy[jj  ][ii  ]-eu->yy[jj-1][ii  ])*para.idy;

			vv_x = +vv->xx[jj  ][ii  ];
			vv_y = +vv->yy[jj  ][ii  ];	
			
			
			
			fprintf(fp, "% 8.7le, ", posx);	//  1
			fprintf(fp, "% 8.7le, ", posy);	//  2
			fprintf(fp, "    0, ");			//  3
			fprintf(fp, "% 8.7le, ", velx);	//  4
			fprintf(fp, "% 8.7le, ", vely);	//  5
			fprintf(fp, "      0, ");		//  6
			fprintf(fp, "% 8.7le, ", pres);	//  7
			fprintf(fp, "% 8.7le, ", divu);	//  8
			fprintf(fp, "% 8.7le, ", rot);	//  9
			fprintf(fp, "% 8.7le, ", phir);	// 10
			fprintf(fp, "% 8.7le, ", phim);	// 11
			fprintf(fp, "% 8.7le, ", phif);	// 12
			fprintf(fp, "% 8.7le, ", phit);	// 13
			fprintf(fp, "% 8.7le, ", lvm);	// 14
			fprintf(fp, "% 8.7le, ", dlt);	// 15
			fprintf(fp, "% 8.7le, ", extx);	// 16
			fprintf(fp, "% 8.7le, ", exty);	// 17
			fprintf(fp, "% 8.7le, ", dive);	// 18
			fprintf(fp, "% 8.7le, ", sftx);	// 19
			fprintf(fp, "% 8.7le, ", sfty);	// 20
			fprintf(fp, "% 8.7le, ", sfd);	// 21
			fprintf(fp, "% 8.7le, ", lvf);	// 22
			fprintf(fp, "% 8.7le, ", vv_x);	// 23
			fprintf(fp, "% 8.7le, ", vv_y);	// 24
			fprintf(fp, "% 8.7le, ", 0.25*(rns->xx[jj  ][ii  ]+rns->xx[jj  ][ii-1]+rns->xx[jj-1][ii  ]+rns->xx[jj-1][ii-1]));	// 25
			fprintf(fp, "% 8.7le, ", 0.25*(rns->yy[jj  ][ii  ]+rns->yy[jj  ][ii-1]+rns->yy[jj-1][ii  ]+rns->yy[jj-1][ii-1]));	// 26
			fprintf(fp, "% 8.7le, ", rnsc->xx[jj][ii]);	// 27
			fprintf(fp, "% 8.7le, ", rnsc->yy[jj][ii]);	// 28
			fprintf(fp, "% 8.7le, ", 0.25*(rnf->xx[jj  ][ii  ]+rnf->xx[jj  ][ii-1]+rnf->xx[jj-1][ii  ]+rnf->xx[jj-1][ii-1]));	// 29
			fprintf(fp, "% 8.7le, ", 0.25*(rnf->yy[jj  ][ii  ]+rnf->yy[jj  ][ii-1]+rnf->yy[jj-1][ii  ]+rnf->yy[jj-1][ii-1]));	// 30
			fprintf(fp, "% 8.7le, ", rnfc->xx[jj][ii]);	// 31
			fprintf(fp, "% 8.7le, ", rnfc->yy[jj][ii]);	// 32
			
	

			fprintf(fp, "\n");
		}
		fprintf(fp, "\n");
	}
	

	fclose(fp);
	
	// sprintf(sys,"move %s %s\n",File, Dir);
	sprintf(sys,"mv %s %s\n",File, Dir);
	system(sys);
}

// void write_core(char File[], char Dir[], coord *uu, double **pp, double **ho, double **hi, double ***lv, coord *eu, double **ep)
// {
	// FILE *fp;
	// char sys[256];
	// int ii, jj;
	
	// double posx, posy;
	// double velx, vely;
	// double extx, exty;
	// double pres;
	// double extp;
	// double div;
	// double rot;
	// double phir, phim;
	// double lv0, lv2, lv3, lv4;

	
	
	// if((fp=fopen(File, "w")) == NULL) {
		// printf("ERROR; can not open %s\n", File);
		// exit(1);
	// }
	// printf("  writng: %s\n",File);
	
	// fprintf(fp,"#dataformat, 5\n" );
	// fprintf(fp,"#,%d, %d\n", para.nx, para.ny);
	// fprintf(fp,"#xx[m], yy[m], zz[m], uu[m/s], vv[m/s], ww[m/s], ");
	// fprintf(fp,"pp[m/s^2], phim[-], phir[-], ");
	// fprintf(fp,"lv0[-], lv1[-], lv2[-], lv3[-], lv4, [-]");
	// fprintf(fp,"\n");
	
	// for (jj=1; jj<para.ny+3; jj++){
		// for (ii=1; ii<para.nx+3; ii++){
			
			// posx = para.dx*(ii-1.5)-0.5*para.ly;
			// posy = para.dy*(jj-1.5)-0.5*para.ly;
			
			// velx = +0.50*uu->xx[jj  ][ii-1]
				   // +0.50*uu->xx[jj  ][ii  ];
			// vely = +0.50*uu->yy[jj-1][ii  ]
				   // +0.50*uu->yy[jj  ][ii  ];			
			
			// fprintf(fp, "% 8.7lf, ", posx);
			// fprintf(fp, "% 8.7lf, ", posy);
			// fprintf(fp, " 0, ");
			// fprintf(fp, "% 8.7lf, ", velx);
			// fprintf(fp, "% 8.7lf, ", vely);
			// fprintf(fp, " 0, ");
			// fprintf(fp, "% 8.7lf, ", pp[jj][ii]);
			// fprintf(fp, "% 8.7le, ", hi[jj][ii]);
			// fprintf(fp, "% 8.7le, ", ho[jj][ii]);
			// fprintf(fp, "% 8.7le, ", lv[0][jj][ii]);
			// fprintf(fp, "% 8.7le, ", lv[1][jj][ii]);
			// fprintf(fp, "% 8.7le, ", lv[2][jj][ii]);
			// fprintf(fp, "% 8.7le, ", lv[3][jj][ii]);
			// fprintf(fp, "% 8.7le, ", lv[4][jj][ii]);
			// fprintf(fp, "0, ");
			// fprintf(fp, "\n");
		// }
		// fprintf(fp, "\n");
	// }
	

	// fclose(fp);
	
	// sprintf(sys,"move %s %s\n",File, Dir);
	// system(sys);
// }

