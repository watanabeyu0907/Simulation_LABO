/*
この章では、セルの端点のデータを取るのではなく、セル中心の値を抽出する。
*/

void write_core(char File[], char Dir[], coord *uu, double **pp, double **hr, double **hm, 
	double **hf, double **ht, double **dl, double **lm, coord *eu, coord *st, double **sd, double **lf,  coord *vv,
	tensor *ss, tensor *tau, coord *afp, coord *afv, double **amp, double **amv,
	tensor *ss_ue, tensor *tau_ue, coord *afp_ue, coord *afv_ue, double **amp_ue, double **amv_ue,
	tensor *sse, tensor *tau_sse, coord *afp_sse, coord *afv_sse, double **amp_sse, double **amv_sse,
	tensor *taue, coord *afp_taue, coord *afv_taue, double **amp_taue, double **amv_taue,	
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
	
	double vv_x, vv_y;

	double ss_xx, ss_xy, ss_yx, ss_yy;
	double tau_xx, tau_xy, tau_yx, tau_yy;
	double afp_xx, afp_yy;
	double afv_xx, afv_yy;
	double ampv, amvv;

	
	double ss_ue_xx, ss_ue_xy, ss_ue_yx, ss_ue_yy;
	double tau_ue_xx, tau_ue_xy, tau_ue_yx, tau_ue_yy;
	double afp_ue_xx, afp_ue_yy;
	double afv_ue_xx, afv_ue_yy;
	double ampv_ue, amvv_ue;

	double sse_xx, sse_xy, sse_yx, sse_yy;
	double tau_sse_xx, tau_sse_xy, tau_sse_yx, tau_sse_yy;
	double afp_sse_xx, afp_sse_yy;
	double afv_sse_xx, afv_sse_yy;
	double ampv_sse, amvv_sse;

	double taue_xx, taue_xy, taue_yx, taue_yy;
	double afp_taue_xx, afp_taue_yy;
	double afv_taue_xx, afv_taue_yy;
	double ampv_taue, amvv_taue;

	double rns_x, rns_y;
	double rnsc_x, rnsc_y;

	double rnf_x, rnf_y;
	double rnfc_x, rnfc_y;
	
	
	if((fp=fopen(File, "w")) == NULL) {
		printf("ERROR; can not open %s\n", File);
		exit(1);
	}
	printf("  writng: %s\n",File);
	
	fprintf(fp,"#dataformat, 5\n" );
	fprintf(fp,"#,%d, %d\n#", para.nx, para.ny);
	for (ii=0; ii<100; ii++) fprintf(fp,"%15d,",ii+1);
	fprintf(fp,"\n");
	fprintf(fp,"#        xx[m],          yy[m],          zz[m],");
	fprintf(fp,"        uu[m/s],        vv[m/s],        ww[m/s],");
	fprintf(fp,"      pp[m/s^2],      divu[1/s],       omg[1/s],");
	fprintf(fp,"        phir[-],        phim[-],        phif[-],        phit[-],");
	fprintf(fp,"         lvm[-],         dlt[-],");
	fprintf(fp,"        eu[m/s],        ev[m/s],      dive[m/s],");
	fprintf(fp,"  surf_x[m/s^2],  surf_y[m/s^2],");
	fprintf(fp,"         sfd[-],         lvf[-],");
	fprintf(fp,"     vvv_x[m/s],     vvv_y[m/s],");

	fprintf(fp,"       ss_xx[-],       ss_xy[-],");
	fprintf(fp,"       ss_yx[-],       ss_yy[-],");
	fprintf(fp,"      tau_xx[-],      tau_xy[-],");
	fprintf(fp,"      tau_yx[-],      tau_yy[-],");
	fprintf(fp,"      afp_xx[-],      afp_yy[-],");
	fprintf(fp,"      afv_xx[-],      afv_yy[-],");
	fprintf(fp,"         amp[-],         amv[-],");

	fprintf(fp,"    ss_ue_xx[-],    ss_ue_xy[-],");
	fprintf(fp,"    ss_ue_yx[-],    ss_ue_yy[-],");
	fprintf(fp,"   tau_ue_xx[-],   tau_ue_xy[-],");
	fprintf(fp,"   tau_ue_yx[-],   tau_ue_yy[-],");
	fprintf(fp,"   afp_ue_xx[-],   afp_ue_yy[-],");
	fprintf(fp,"   afv_ue_xx[-],   afv_ue_yy[-],");
	fprintf(fp,"      amp_ue[-],      amv_ue[-],");


	fprintf(fp,"      sse_xx[-],      sse_xy[-],");
	fprintf(fp,"      sse_yx[-],      sse_yy[-],");
	fprintf(fp,"  tau_sse_xx[-],  tau_sse_xy[-],");
	fprintf(fp,"  tau_sse_yx[-],  tau_sse_yy[-],");
	fprintf(fp,"  afp_sse_xx[-],  afp_sse_yy[-],");
	fprintf(fp,"  afv_sse_xx[-],  afv_sse_yy[-],");
	fprintf(fp,"     amp_sse[-],     amv_sse[-],");

	fprintf(fp,"     taue_xx[-],     taue_xy[-],");
	fprintf(fp,"     taue_yx[-],     taue_yy[-],");
	fprintf(fp," afp_taue_xx[-], afp_taue_yy[-],");
	fprintf(fp," afv_taue_xx[-], afv_taue_yy[-],");
	fprintf(fp,"    amp_taue[-],    amv_taue[-],");	


	fprintf(fp,"     grlvs_x[-],     grlvs_y[-],");
	fprintf(fp,"unit_grlvs_x[-],unit_grlvs_y[-],");
	fprintf(fp,"     grlvf_x[-],     grlvf_y[-],");
	fprintf(fp,"unit_grlvf_x[-],unit_grlvf_y[-],");

	// fprintf(fp,"unit_grlvt_x[-],unit_grlvt_y[-],");
	// fprintf(fp,"     stp_x[N/m],     stp_y[N/m],");

	fprintf(fp,"\n");
	
	for (jj=1; jj<para.ny+3; jj++){
	for (ii=1; ii<para.nx+3; ii++){
			
			posx = para.dx*(ii-1.5)-0.5*para.lx*para.nx/(double)(para.nx-8);
			posy = para.dy*(jj-1.5)-0.5*para.ly*para.ny/(double)(para.ny-8);
			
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
			#pragma region calc_rot 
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
			#pragma endregion calc_rot 
			divu = +(uu->xx[jj  ][ii  ]-uu->xx[jj  ][ii-1])*para.idx
				   +(uu->yy[jj  ][ii  ]-uu->yy[jj-1][ii  ])*para.idy;
			dive = +(eu->xx[jj  ][ii  ]-eu->xx[jj  ][ii-1])*para.idx
				   +(eu->yy[jj  ][ii  ]-eu->yy[jj-1][ii  ])*para.idy;

			vv_x = +vv->xx[jj  ][ii  ];
			vv_y = +vv->yy[jj  ][ii  ];

			ss_xx  = ss->xx[jj][ii];
			ss_xy  = ss->xy[jj][ii];
			ss_yx  = ss->yx[jj][ii];
			ss_yy  = ss->yy[jj][ii];
			tau_xx = tau->xx[jj][ii];
			tau_xy = tau->xy[jj][ii];
			tau_yx = tau->yx[jj][ii];
			tau_yy = tau->yy[jj][ii];
			afp_xx = afp->xx[jj][ii];
			afp_yy = afp->yy[jj][ii];
			afv_xx = afv->xx[jj][ii];
			afv_yy = afv->yy[jj][ii];
			ampv  = amp[jj][ii];
			amvv  = amv[jj][ii];

			
			ss_ue_xx  = ss_ue->xx[jj][ii];
			ss_ue_xy  = ss_ue->xy[jj][ii];
			ss_ue_yx  = ss_ue->yx[jj][ii];
			ss_ue_yy  = ss_ue->yy[jj][ii];
			tau_ue_xx = tau_ue->xx[jj][ii];
			tau_ue_xy = tau_ue->xy[jj][ii];
			tau_ue_yx = tau_ue->yx[jj][ii];
			tau_ue_yy = tau_ue->yy[jj][ii];
			afp_ue_xx = afp_ue->xx[jj][ii];
			afp_ue_yy = afp_ue->yy[jj][ii];
			afv_ue_xx = afv_ue->xx[jj][ii];
			afv_ue_yy = afv_ue->yy[jj][ii];
			ampv_ue  = amp_ue[jj][ii];
			amvv_ue  = amv_ue[jj][ii];

			sse_xx  = sse->xx[jj][ii];
			sse_xy  = sse->xy[jj][ii];
			sse_yx  = sse->yx[jj][ii];
			sse_yy  = sse->yy[jj][ii];
			tau_sse_xx = tau_sse->xx[jj][ii];
			tau_sse_xy = tau_sse->xy[jj][ii];
			tau_sse_yx = tau_sse->yx[jj][ii];
			tau_sse_yy = tau_sse->yy[jj][ii];
			afp_sse_xx = afp_sse->xx[jj][ii];
			afp_sse_yy = afp_sse->yy[jj][ii];
			afv_sse_xx = afv_sse->xx[jj][ii];
			afv_sse_yy = afv_sse->yy[jj][ii];
			ampv_sse  = amp_sse[jj][ii];
			amvv_sse  = amv_sse[jj][ii];
			
			taue_xx = taue->xx[jj][ii];
			taue_xy = taue->xy[jj][ii];
			taue_yx = taue->yx[jj][ii];
			taue_yy = taue->yy[jj][ii];
			afp_taue_xx = afp_taue->xx[jj][ii];
			afp_taue_yy = afp_taue->yy[jj][ii];
			afv_taue_xx = afv_taue->xx[jj][ii];
			afv_taue_yy = afv_taue->yy[jj][ii];
			ampv_taue  = amp_taue[jj][ii];
			amvv_taue  = amv_taue[jj][ii];			



			rns_x =0.25*(rns->xx[jj  ][ii  ]
						+rns->xx[jj  ][ii-1]
						+rns->xx[jj-1][ii  ]
						+rns->xx[jj-1][ii-1]);
			rns_y =0.25*(rns->yy[jj  ][ii  ]
						+rns->yy[jj  ][ii-1]
						+rns->yy[jj-1][ii  ]
						+rns->yy[jj-1][ii-1]);
			rnsc_x = rnsc->xx[jj][ii];
			rnsc_y = rnsc->yy[jj][ii];

			rnf_x =0.25*(rnf->xx[jj  ][ii  ]
						+rnf->xx[jj  ][ii-1]
						+rnf->xx[jj-1][ii  ]
						+rnf->xx[jj-1][ii-1]);
			rnf_y =0.25*(rnf->yy[jj  ][ii  ]
						+rnf->yy[jj  ][ii-1]
						+rnf->yy[jj-1][ii  ]
						+rnf->yy[jj-1][ii-1]);
			rnfc_x = rnfc->xx[jj][ii];
			rnfc_y = rnfc->yy[jj][ii];

			
			
			
			fprintf(fp, "% 8.7le, ", posx);	//  1
			fprintf(fp, "% 8.7le, ", posy);	//  2
			fprintf(fp, "% 8.7le, ",  0.0);			//  3
			fprintf(fp, "% 8.7le, ", velx);	//  4
			fprintf(fp, "% 8.7le, ", vely);	//  5
			fprintf(fp, "% 8.7le, ",  0.0);		//  6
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

			fprintf(fp, "% 8.7le, ", ss_xx);
			fprintf(fp, "% 8.7le, ", ss_xy);
			fprintf(fp, "% 8.7le, ", ss_yx);
			fprintf(fp, "% 8.7le, ", ss_yy);
			fprintf(fp, "% 8.7le, ", tau_xx);
			fprintf(fp, "% 8.7le, ", tau_xy);
			fprintf(fp, "% 8.7le, ", tau_yx);
			fprintf(fp, "% 8.7le, ", tau_yy);
			fprintf(fp, "% 8.7le, ", afp_xx);
			fprintf(fp, "% 8.7le, ", afp_yy);
			fprintf(fp, "% 8.7le, ", afv_xx);
			fprintf(fp, "% 8.7le, ", afv_yy);
			fprintf(fp, "% 8.7le, ", ampv);
			fprintf(fp, "% 8.7le, ", amvv);

			fprintf(fp, "% 8.7le, ", ss_ue_xx);
			fprintf(fp, "% 8.7le, ", ss_ue_xy);
			fprintf(fp, "% 8.7le, ", ss_ue_yx);
			fprintf(fp, "% 8.7le, ", ss_ue_yy);
			fprintf(fp, "% 8.7le, ", tau_ue_xx);
			fprintf(fp, "% 8.7le, ", tau_ue_xy);
			fprintf(fp, "% 8.7le, ", tau_ue_yx);
			fprintf(fp, "% 8.7le, ", tau_ue_yy);
			fprintf(fp, "% 8.7le, ", afp_ue_xx);
			fprintf(fp, "% 8.7le, ", afp_ue_yy);
			fprintf(fp, "% 8.7le, ", afv_ue_xx);
			fprintf(fp, "% 8.7le, ", afv_ue_yy);
			fprintf(fp, "% 8.7le, ", ampv_ue);
			fprintf(fp, "% 8.7le, ", amvv_ue);

			fprintf(fp, "% 8.7le, ", sse_xx);
			fprintf(fp, "% 8.7le, ", sse_xy);
			fprintf(fp, "% 8.7le, ", sse_yx);
			fprintf(fp, "% 8.7le, ", sse_yy);
			fprintf(fp, "% 8.7le, ", tau_sse_xx);
			fprintf(fp, "% 8.7le, ", tau_sse_xy);
			fprintf(fp, "% 8.7le, ", tau_sse_yx);
			fprintf(fp, "% 8.7le, ", tau_sse_yy);
			fprintf(fp, "% 8.7le, ", afp_sse_xx);
			fprintf(fp, "% 8.7le, ", afp_sse_yy);
			fprintf(fp, "% 8.7le, ", afv_sse_xx);
			fprintf(fp, "% 8.7le, ", afv_sse_yy);
			fprintf(fp, "% 8.7le, ", ampv_sse);
			fprintf(fp, "% 8.7le, ", amvv_sse);

			fprintf(fp, "% 8.7le, ", taue_xx);
			fprintf(fp, "% 8.7le, ", taue_xy);
			fprintf(fp, "% 8.7le, ", taue_yx);
			fprintf(fp, "% 8.7le, ", taue_yy);
			fprintf(fp, "% 8.7le, ", afp_taue_xx);
			fprintf(fp, "% 8.7le, ", afp_taue_yy);
			fprintf(fp, "% 8.7le, ", afv_taue_xx);
			fprintf(fp, "% 8.7le, ", afv_taue_yy);
			fprintf(fp, "% 8.7le, ", ampv_taue);
			fprintf(fp, "% 8.7le, ", amvv_taue);			

			
			
			fprintf(fp, "% 8.7le, ", rns_x);
			fprintf(fp, "% 8.7le, ", rns_y);
			fprintf(fp, "% 8.7le, ", rnsc_x);
			fprintf(fp, "% 8.7le, ", rnsc_y);

			fprintf(fp, "% 8.7le, ", rnf_x);
			fprintf(fp, "% 8.7le, ", rnf_y);
			fprintf(fp, "% 8.7le, ", rnfc_x);
			fprintf(fp, "% 8.7le, ", rnfc_y);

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

