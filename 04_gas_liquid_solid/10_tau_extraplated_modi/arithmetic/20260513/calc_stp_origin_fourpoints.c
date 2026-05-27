/*要件定義書
この関数では粒子にかかる表面張力を計算するために、
calc_surfと同じ方法で、固気液三重点の位置の同定、力の計算を行う。

粒子にかかる固気液三重点の変数を作成
sf1, sf2, sf3: 表面張力による粒子にかかる力
sm1, sm2, sm3: それによるモーメント
 
全領域に対しての、sftの固気液三相流のみの力を実装して、それの足し合わせを行う。
sftpを各格子における固気液三重点にかかる力として実装
surf: 流体領域における表面張力
sftp: 固気液三重点にかかる力(各計算領域にて実装)

sf3.xxはsftp.xxの和として計算する予定。

必要な値


phit3, sft
上記 8つは計算途中で使うための文字列なだけのため、上書きOK


入力
phir, phim, lvs0, lvm3, lvf3, 
phit3()

中間層
rnf, rns, 
rnfc, rnfa,
rnsc, rnsa, 

新実装
rnt //固気液三重点　界面方向ベクトル


出力
cpx   //Contact points X (座標) 
stp //Surface Tension to Particle
sf3
sm3

rnf, rns
*/ 

// calc_stp(lvs0, lvm3, lvf3, rnf, rns, rnfc, rnfa, rnsc, rnsa, rntc, rnta, stpc, stpa, sf3, sm3);
void print_debug_cell(
    int ii, int jj,
    double s00, double s01, double s10, double s11,
    double f00, double f01, double f10, double f11,
    double lvs_c, double lvf_c,
    double lvs_x_raw, double lvs_y_raw,
    double lvf_x_raw, double lvf_y_raw,
    double D,
    double dx, double dy,
    double xc, double yc,
    double dxcell, double dycell,
    double kp
){
    printf("debug cell\n");
    printf("---- ii=%d jj=%d ----\n", ii, jj);

    printf("s = [% .6e % .6e; % .6e % .6e]\n", s00, s01, s10, s11);
    printf("f = [% .6e % .6e; % .6e % .6e]\n", f00, f01, f10, f11);

    printf("lvs_c=% .6e lvf_c=% .6e\n", lvs_c, lvf_c);

    printf("lvs_x_raw=% .6e lvs_y_raw=% .6e\n", lvs_x_raw, lvs_y_raw);
    printf("lvf_x_raw=% .6e lvf_y_raw=% .6e\n", lvf_x_raw, lvf_y_raw);

    printf("D  = % .6e\n", D);
    printf("kp = % .6e\n", kp);

    printf("dx=% .6e dy=% .6e\n", dx, dy);
    printf("dx/dxcell=% .6e dy/dycell=% .6e\n", dxcell, dycell);

    printf("x,y = (% .6e, % .6e)\n", xc + dx, yc + dy);

    if (fabs(lvs_y_raw) > 1.0e-14) {
        double a_s = -lvs_x_raw / lvs_y_raw;
        double b_s = yc - lvs_c / lvs_y_raw + (lvs_x_raw / lvs_y_raw) * xc;
        printf("lvs=0 line: y = % .6e x + % .6e\n", a_s, b_s);
    } else if (fabs(lvs_x_raw) > 1.0e-14) {
        printf("lvs=0 line: vertical x = % .6e\n",
               xc - lvs_c / lvs_x_raw);
    } else {
        printf("lvs=0 line: undefined (|grad_s| ~ 0)\n");
    }

    if (fabs(lvf_y_raw) > 1.0e-14) {
        double a_f = -lvf_x_raw / lvf_y_raw;
        double b_f = yc - lvf_c / lvf_y_raw + (lvf_x_raw / lvf_y_raw) * xc;
        printf("lvf=0 line: y = % .6e x + % .6e\n", a_f, b_f);
    } else if (fabs(lvf_x_raw) > 1.0e-14) {
        printf("lvf=0 line: vertical x = % .6e\n",
               xc - lvf_c / lvf_x_raw);
    } else {
        printf("lvf=0 line: undefined (|grad_f| ~ 0)\n");
    }
}


void calc_stp(double **lvs0, double **lvm3, double **lvf3,
              coord *rnf, coord *rns,
              coord *rnfc, coord *rnfa,
              coord *rnsc, coord *rnsa,
              coord *rnft, coord *rnfr,
              coord1 *cpx, coord1 *rnt, coord1 *stp,
              coord1 *sf3, double *sm3)
{
    int ii, jj, kk;
    int ex1, ey1;
    int ex2, ey2;
    int ex3, ey3;
    int ex4, ey4;

    double q00, q01, q10, q11, qqq;
    double cs, sn, kp;
    double rnx, rny, pnx, pny, tmp;
    double p11, p12, p21, p22;

    double s00, s01, s10, s11;
    double f00, f01, f10, f11;
    double smin, smax, fmin, fmax;
    double lvs_c, lvf_c;
    double lvs_x_raw, lvs_y_raw;
    double lvf_x_raw, lvf_y_raw;
    double lvs_x, lvs_y;
    double lvf_x, lvf_y;
    double D, dx, dy;
    double xc, yc;
    double sfx = 0.0, sfy = 0.0, sfm = 0.0;
    int count = 0;

	printf("\n###################  calc_stp START!!  ####################\n");
    sn = sin(para.ca * pi / 180.0);
    cs = cos(para.ca * pi / 180.0);

    ex1 = para.nx + 1;
    ey1 = para.ny + 1;
    ex2 = para.nx + 2;
    ey2 = para.ny + 2;
    ex3 = para.nx + 3;
    ey3 = para.ny + 3;
    ex4 = para.nx + 4;
    ey4 = para.ny + 4;

    #ifdef _OPENMP
    #pragma omp parallel for \
    default(none) \
    private(ii, jj, tmp) \
    private(q00, q01, q10, q11, qqq) \
    shared(ex3, ey3, para) \
    shared(lvs0, lvm3, lvf3, rnf, rns)
    #endif
    for (jj = 0; jj < ey3; jj++) {
        for (ii = 0; ii < ex3; ii++) {
            q00 = lvf3[jj  ][ii  ];
            q01 = lvf3[jj  ][ii+1];
            q10 = lvf3[jj+1][ii  ];
            q11 = lvf3[jj+1][ii+1];
            qqq = 0.25 * (q00 + q01 + q10 + q11);
            rnf->xx[jj][ii] = (-q00 + q01 - q10 + q11) * para.idx * 0.5;
            rnf->yy[jj][ii] = (-q00 - q01 + q10 + q11) * para.idy * 0.5;

            q00 = lvm3[jj  ][ii  ];
            q01 = lvm3[jj  ][ii+1];
            q10 = lvm3[jj+1][ii  ];
            q11 = lvm3[jj+1][ii+1];
            qqq = 0.25 * (q00 + q01 + q10 + q11);
            if (fabs(qqq) < 2.5) {
                rns->xx[jj][ii] = (-q00 + q01 - q10 + q11) * para.idx * 0.5;
                rns->yy[jj][ii] = (-q00 - q01 + q10 + q11) * para.idy * 0.5;
            }

            q00 = lvs0[jj  ][ii  ];
            q01 = lvs0[jj  ][ii+1];
            q10 = lvs0[jj+1][ii  ];
            q11 = lvs0[jj+1][ii+1];
            qqq = 0.25 * (q00 + q01 + q10 + q11);
            if (fabs(qqq) < 2.5) {
                rns->xx[jj][ii] = (-q00 + q01 - q10 + q11) * para.idx * 0.5;
                rns->yy[jj][ii] = (-q00 - q01 + q10 + q11) * para.idy * 0.5;
            }
        }
    }

    #ifdef _OPENMP
    #pragma omp parallel for \
    default(none) \
    private(ii, jj) \
    private(rnx, rny, tmp) \
    shared(ex4, ey4, rnf, rns, rnfc, rnsc)
    #endif
    for (jj = 1; jj < ey4; jj++) {
        for (ii = 1; ii < ex4; ii++) {
            rnx = (rnf->xx[jj-1][ii-1] + rnf->xx[jj-1][ii] +
                   rnf->xx[jj  ][ii-1] + rnf->xx[jj  ][ii]) * 0.25;
            rny = (rnf->yy[jj-1][ii-1] + rnf->yy[jj-1][ii] +
                   rnf->yy[jj  ][ii-1] + rnf->yy[jj  ][ii]) * 0.25;
            tmp = 1.0 / sqrt(rnx*rnx + rny*rny + 1.0e-99);
            rnfc->xx[jj][ii] = rnx * tmp;
            rnfc->yy[jj][ii] = rny * tmp;

            rnx = (rns->xx[jj-1][ii-1] + rns->xx[jj-1][ii] +
                   rns->xx[jj  ][ii-1] + rns->xx[jj  ][ii]) * 0.25;
            rny = (rns->yy[jj-1][ii-1] + rns->yy[jj-1][ii] +
                   rns->yy[jj  ][ii-1] + rns->yy[jj  ][ii]) * 0.25;
            tmp = 1.0 / sqrt(rnx*rnx + rny*rny + 1.0e-99);
            rnsc->xx[jj][ii] = rnx * tmp;
            rnsc->yy[jj][ii] = rny * tmp;
        }
    }

    #ifdef _OPENMP
    #pragma omp parallel for \
    default(none) \
    private(ii, jj) \
    private(rnx, rny, tmp) \
    shared(ex4, ey4, rnf, rns, rnfa, rnsa)
    #endif
    for (jj = 0; jj < ey4; jj++) {
        for (ii = 0; ii < ex4; ii++) {
            rnx = rnf->xx[jj][ii];
            rny = rnf->yy[jj][ii];
            tmp = 1.0 / sqrt(rnx*rnx + rny*rny + 1.0e-99);
            rnfa->xx[jj][ii] = rnx * tmp;
            rnfa->yy[jj][ii] = rny * tmp;

            rnx = rns->xx[jj][ii];
            rny = rns->yy[jj][ii];
            tmp = 1.0 / sqrt(rnx*rnx + rny*rny + 1.0e-99);
            rnsa->xx[jj][ii] = rnx * tmp;
            rnsa->yy[jj][ii] = rny * tmp;
        }
    }

    #ifdef _OPENMP
    #pragma omp parallel for \
    default(none) \
    private(ii, jj) \
    private(rnx, rny, tmp) \
    shared(ex4, ey4, rnf, rnft)
    #endif
    for (jj = 1; jj < ey4; jj++) {
        for (ii = 1; ii < ex4; ii++) {
            rnx = (rnf->xx[jj][ii-1] + rnf->xx[jj][ii]) * 0.5;
            rny = (rnf->yy[jj][ii-1] + rnf->yy[jj][ii]) * 0.5;
            tmp = 1.0 / sqrt(rnx*rnx + rny*rny + 1.0e-99);
            rnft->xx[jj][ii] = rnx * tmp;
            rnft->yy[jj][ii] = rny * tmp;
        }
    }

    #ifdef _OPENMP
    #pragma omp parallel for \
    default(none) \
    private(ii, jj) \
    private(rnx, rny, tmp) \
    shared(ex4, ey4, rnf, rnfr)
    #endif
    for (jj = 1; jj < ey4; jj++) {
        for (ii = 1; ii < ex4; ii++) {
            rnx = (rnf->xx[jj-1][ii] + rnf->xx[jj][ii]) * 0.5;
            rny = (rnf->yy[jj-1][ii] + rnf->yy[jj][ii]) * 0.5;
            tmp = 1.0 / sqrt(rnx*rnx + rny*rny + 1.0e-99);
            rnfr->xx[jj][ii] = rnx * tmp;
            rnfr->yy[jj][ii] = rny * tmp;
        }
    }

    #ifdef _OPENMP
    #pragma omp parallel for \
    default(none) \
    private(kk) \
    shared(para, cpx, rnt, stp)
    #endif
    for (kk = 0; kk < para.count; kk++) {
        cpx->xx[kk] = 0.0;
        cpx->yy[kk] = 0.0;
        rnt->xx[kk] = 0.0;
        rnt->yy[kk] = 0.0;
        stp->xx[kk] = 0.0;
        stp->yy[kk] = 0.0;
    }

    printf("		calc_stp_before loop\n");

    #ifdef _OPENMP
    #pragma omp parallel for \
    default(none) \
    private(ii, jj, s00, s01, s10, s11, f00, f01, f10, f11) \
    private(smin, smax, fmin, fmax, lvs_c, lvf_c) \
    private(lvs_x_raw, lvs_y_raw, lvf_x_raw, lvf_y_raw) \
    private(lvs_x, lvs_y, lvf_x, lvf_y) \
    private(D, dx, dy, xc, yc, tmp, kp) \
    private(p11, p12, p21, p22, pnx, pny, rnx, rny) \
    shared(lvm3, lvf3, cpx, rnt, stp, count) \
    shared(para, ex3, ey3, cs, sn) \
    shared(rnfa, rnsa, rnft, rnfr) \
    reduction(+:sfx, sfy, sfm)
    #endif
    for (jj = 0; jj < ey3; jj++) {
        for (ii = 0; ii < ex3; ii++) {

            s00 = lvm3[jj  ][ii  ];
            s01 = lvm3[jj  ][ii+1];
            s10 = lvm3[jj+1][ii  ];
            s11 = lvm3[jj+1][ii+1];

            f00 = lvf3[jj  ][ii  ];
            f01 = lvf3[jj  ][ii+1];
            f10 = lvf3[jj+1][ii  ];
            f11 = lvf3[jj+1][ii+1];

            smin = MIN(MIN(s00, s01), MIN(s10, s11));
            smax = MAX(MAX(s00, s01), MAX(s10, s11));
            fmin = MIN(MIN(f00, f01), MIN(f10, f11));
            fmax = MAX(MAX(f00, f01), MAX(f10, f11));

            if (!(smin <= 0.0 && smax >= 0.0 &&
                  fmin <= 0.0 && fmax >= 0.0)) {
                continue;
            }

            lvs_c = 0.25 * (s00 + s01 + s10 + s11);
            lvf_c = 0.25 * (f00 + f01 + f10 + f11);

            lvs_x_raw = (-s00 + s01 - s10 + s11) * 0.5 * para.idx;
            lvs_y_raw = (-s00 - s01 + s10 + s11) * 0.5 * para.idy;
            lvf_x_raw = (-f00 + f01 - f10 + f11) * 0.5 * para.idx;
            lvf_y_raw = (-f00 - f01 + f10 + f11) * 0.5 * para.idy;

            D = lvs_x_raw * lvf_y_raw - lvs_y_raw * lvf_x_raw;

            xc = para.dx * (ii - 1) - 0.5 * para.lx;
            yc = para.dy * (jj - 1) - 0.5 * para.ly;

            kp = (-rnft->xx[jj][ii] + rnft->xx[jj][ii+1]) * para.idx
               + (-rnfr->yy[jj][ii] + rnfr->yy[jj+1][ii]) * para.idy;



            if (fabs(D) < 1.0e-14) {
                #ifdef _OPENMP
                #pragma omp critical
                #endif
                {
                    printf("WARNING!!!: D = % .6e\n", D);
                    print_debug_cell(
                        ii, jj, s00, s01, s10, s11, f00, f01, f10, f11,
                        lvs_c, lvf_c, lvs_x_raw, lvs_y_raw, lvf_x_raw, lvf_y_raw,
                        D, 0.0, 0.0, xc, yc, 0.0, 0.0, kp
                    );
                }
                continue;
            }

            dx = (-lvs_c * lvf_y_raw + lvf_c * lvs_y_raw) / D;
            dy = ( lvs_c * lvf_x_raw - lvf_c * lvs_x_raw) / D;


            if (fabs(lvs_c) >= 2.5) {
                #ifdef _OPENMP
                #pragma omp critical
                #endif
                {
                    printf("\nWARNING!!!: lvs_c = % .6e\n", lvs_c);
                    print_debug_cell(
                        ii, jj, s00, s01, s10, s11, f00, f01, f10, f11,
                        lvs_c, lvf_c, lvs_x_raw, lvs_y_raw, lvf_x_raw, lvf_y_raw,
                        D, 0.0, 0.0, xc, yc, 0.0, 0.0, kp
                    );
                }
                continue;
            }			

            if (!(fabs(lvf_c) < 2.5 && fabs(lvs_c) < 1.5)) {
                #ifdef _OPENMP
                #pragma omp critical
                #endif
                {
                    printf("\nWARNING!!! lvs_c. lss_ccondition failed at ii=%d jj=%d\n", ii, jj);
                    printf("lvf_c = % .6e (|lvf_c| < 2.5 ? %d)\n", lvf_c, fabs(lvf_c) < 2.5);
                    printf("lvs_c = % .6e (|lvs_c| < 1.5 ? %d)\n", lvs_c, fabs(lvs_c) < 1.5);
                    print_debug_cell(
                        ii, jj, s00, s01, s10, s11, f00, f01, f10, f11,
                        lvs_c, lvf_c, lvs_x_raw, lvs_y_raw, lvf_x_raw, lvf_y_raw,
                        D, dx, dy, xc, yc, dx / para.dx, dy / para.dy, kp
                    );
                }
                continue;
            }

			if (!(fabs(dx) <= 0.5 * para.dx && fabs(dy) <= 0.5 * para.dy)) {
                #ifdef _OPENMP
                #pragma omp critical
                #endif
                {
                    printf("\nWARNING!!! dx, dy, condition failed at ii=%d jj=%d\n", ii, jj);
					printf("dx=% .6e dy=% .6e\n", dx, dy);
					printf("dx/dxcell=% .6e dy/dycell=% .6e\n", dx*para.idx, dy*para.idy);			
                    print_debug_cell(
                        ii, jj, s00, s01, s10, s11, f00, f01, f10, f11,
                        lvs_c, lvf_c, lvs_x_raw, lvs_y_raw, lvf_x_raw, lvf_y_raw,
                        D, dx, dy, xc, yc, dx / para.dx, dy / para.dy, kp
                    );
                }
                continue;
            }
			
            if (fabs(kp) > 2.0 * para.idx) {
                #ifdef _OPENMP
                #pragma omp critical
                #endif
                {
                    printf("\nWARNING!!!: kp = % .6e, kp*dx = % .6e\n", kp, kp * para.dx);
                    print_debug_cell(
                        ii, jj, s00, s01, s10, s11, f00, f01, f10, f11,
                        lvs_c, lvf_c, lvs_x_raw, lvs_y_raw, lvf_x_raw, lvf_y_raw,
                        D, 0.0, 0.0, xc, yc, 0.0, 0.0, kp
                    );
                }
                continue;
            }

            tmp = 1.0 / sqrt(lvs_x_raw*lvs_x_raw + lvs_y_raw*lvs_y_raw + 1.0e-99);
            lvs_x = lvs_x_raw * tmp;
            lvs_y = lvs_y_raw * tmp;

            tmp = 1.0 / sqrt(lvf_x_raw*lvf_x_raw + lvf_y_raw*lvf_y_raw + 1.0e-99);
            lvf_x = lvf_x_raw * tmp;
            lvf_y = lvf_y_raw * tmp;

            p11 = 1.0 - rnsa->xx[jj][ii] * rnsa->xx[jj][ii];
            p22 = 1.0 - rnsa->yy[jj][ii] * rnsa->yy[jj][ii];
            p12 = -rnsa->xx[jj][ii] * rnsa->yy[jj][ii];
            p21 = p12;

            pnx = p11 * rnfa->xx[jj][ii] + p12 * rnfa->yy[jj][ii];
            pny = p21 * rnfa->xx[jj][ii] + p22 * rnfa->yy[jj][ii];

            tmp = 1.0 / sqrt(pnx*pnx + pny*pny + 1.0e-99);

            #ifdef _OPENMP
            #pragma omp critical
            #endif
            {
                int my_count;

                if (count >= para.count) {
                    printf("\nERROR: reached count(calc_stp). count=%d para.count=%d\n",
                           count, para.count);
                    fprintf(stderr,
                            "ERROR: reached count(calc_stp). count=%d para.count=%d\n",
                            count, para.count);
                    fflush(stdout);
                    fflush(stderr);
                    exit(EXIT_FAILURE);
                }

                my_count = count;
                count++;

                cpx->xx[my_count] = xc + dx;
                cpx->yy[my_count] = yc + dy;

                rnt->xx[my_count] = -fabs(sn) * rnsa->xx[jj][ii] - cs * tmp * pnx;
                rnt->yy[my_count] = -fabs(sn) * rnsa->yy[jj][ii] - cs * tmp * pny;

                stp->xx[my_count] = para.si * rnt->xx[my_count];
                stp->yy[my_count] = para.si * rnt->yy[my_count];

                sfx += stp->xx[my_count];
                sfy += stp->yy[my_count];

                printf("\n[CP %d]\n", my_count);
                print_debug_cell(
                    ii, jj, s00, s01, s10, s11, f00, f01, f10, f11,
                    lvs_c, lvf_c, lvs_x_raw, lvs_y_raw, lvf_x_raw, lvf_y_raw,
                    D, dx, dy, xc, yc, dx / para.dx, dy / para.dy, kp
                );
                printf("grad  = (% .6e, % .6e)\n", rnt->xx[my_count], rnt->yy[my_count]);
                printf("force = (% .6e, % .6e)\n", stp->xx[my_count], stp->yy[my_count]);
            }
        }
    }

    if (para.count > 1) {
        if (cpx->xx[1] == 0.0 && cpx->yy[1] == 0.0) {
            printf("\nWARNING!!!: cpx->xx[1] == 0.0, cpx->yy[1] == 0.0\n");
        }
    }

    sf3->xx[0] = sfx;
    sf3->yy[0] = sfy;
    sm3[0]     = sfm;
	printf("###################  calc_stp END!!  ####################\n\n");

}



	/*これからやるべきこと、ii,jj~ii+1,jj+1にて正負入れ替わりがあるかの識別
	ある場合
	⇒三重点の位置を取得、三重点の方向ベクトルを出す。

	*/
	
	// #ifdef _OPENMP
	// #pragma omp parallel for \
	// default(none) \
	// private(ii, jj) \
	// private(rnx, rny, pnx, pny, tmp, qf, qs) \
	// shared(p11, p12, p21, p22, sn, cs)  \
	// shared(para, ex4, ey4, rnf, rns, rnfc, rnsc, lvs0, lvf3, lvm3) \
	// shared(rntc, stpc) 
	// #endif
	// for(jj=1; jj<ey4; jj++){
	// for(ii=1; ii<ex4; ii++){
	// 	qf = fabs(lvf3[jj][ii]);
	// 	qs = MIN(fabs(lvs0[jj][ii]), fabs(lvm3[jj][ii]));
	// 	if(qf < 2.5
	// 	&& qs < 1.5)
	// 	{
	// 		p11 = 1.0   - rnsc->xx[jj][ii]*rnsc->xx[jj][ii];
	// 		p22 = 1.0   - rnsc->yy[jj][ii]*rnsc->yy[jj][ii];
	// 		p12 = p21 = - rnsc->xx[jj][ii]*rnsc->yy[jj][ii];
	// 		rnx = rnfc->xx[jj][ii];
	// 		rny = rnfc->yy[jj][ii];
	// 		pnx = p11*rnx + p12*rny;
	// 		pny = p21*rnx + p22*rny;
	// 		tmp = 1.0/sqrt(pow(pnx,2.0)+pow(pny,2.0)+1.0e-99);
	// 		// rnfc->xx[jj][ii] = -cs*rnsc->xx[jj][ii] + fabs(sn)*tmp*pnx;
	// 		// rnfc->yy[jj][ii] = -cs*rnsc->yy[jj][ii] + fabs(sn)*tmp*pny;
    //         // new!!
	// 		rntc->xx[jj][ii] = -cs*rnsc->xx[jj][ii] + fabs(sn)*tmp*pnx;
	// 		rntc->yy[jj][ii] = -cs*rnsc->yy[jj][ii] + fabs(sn)*tmp*pny;            
    //         stpc->xx[jj][ii] = para.si*rntc->xx[jj][ii];
	// 		stpc->yy[jj][ii] = para.si*rntc->yy[jj][ii];
	// 	}
	// }
	// }
	
	// #ifdef _OPENMP
	// #pragma omp parallel for \
	// default(none) \
	// private(ii, jj) \
	// private(rnx, rny, pnx, pny, tmp, qf, qs) \
	// shared(p11, p12, p21, p22, sn, cs)  \
	// shared(para, ex3, ey3, rnf, rns, rnfa, rnsa, lvs0, lvm3, lvf3) \
	// shared(rnta, stpa)
	// #endif
	// for(jj=0; jj<ey3; jj++){
	// for(ii=0; ii<ex3; ii++){
	// 	qf =     fabs(0.25*(+lvf3[jj  ][ii  ]
	// 						+lvf3[jj  ][ii+1]
	// 						+lvf3[jj+1][ii  ]
	// 						+lvf3[jj+1][ii+1]));
	// 	qs = MIN(fabs((lvs0[jj  ][ii  ]
	// 				  +lvs0[jj  ][ii+1]
	// 				  +lvs0[jj+1][ii  ]
	// 				  +lvs0[jj+1][ii+1])*0.25),
	// 			 fabs((lvm3[jj  ][ii  ]
	// 				  +lvm3[jj  ][ii+1]
	// 				  +lvm3[jj+1][ii  ]
	// 				  +lvm3[jj+1][ii+1])*0.25));
	// 	if(qf < 2.5
	// 	&& qs < 1.5)
	// 	{
	// 		p11 = 1.0   - rnsa->xx[jj][ii]*rnsa->xx[jj][ii];
	// 		p22 = 1.0   - rnsa->yy[jj][ii]*rnsa->yy[jj][ii];
	// 		p12 = p21 = - rnsa->xx[jj][ii]*rnsa->yy[jj][ii];
	// 		rnx = rnfa->xx[jj][ii];
	// 		rny = rnfa->yy[jj][ii];
	// 		pnx = p11*rnx + p12*rny;
	// 		pny = p21*rnx + p22*rny;
	// 		tmp = 1.0/sqrt(pow(pnx,2.0)+pow(pny,2.0)+1.0e-99);
	// 		// rnfa->xx[jj][ii] = -cs*rnsa->xx[jj][ii] + fabs(sn)*tmp*pnx;
	// 		// rnfa->yy[jj][ii] = -cs*rnsa->yy[jj][ii] + fabs(sn)*tmp*pny;
    //         // new!!
    //         rnta->xx[jj][ii] = -cs*rnsa->xx[jj][ii] + fabs(sn)*tmp*pnx;
	// 		rnta->yy[jj][ii] = -cs*rnsa->yy[jj][ii] + fabs(sn)*tmp*pny;
	// 		stpa->xx[jj][ii] = para.si*rnta->yy[jj][ii];
	// 		stpa->yy[jj][ii] = para.si*rnta->yy[jj][ii];
    //     }
	// }
	// }


	// double sfx = 0.0;
	// double sfy = 0.0;
	// double sfm = 0.0;

    // #ifdef _OPENMP
	// #pragma omp parallel for \
	// default(none) \
	// private(ii, jj) \
	// shared(stpc,ex3,ey3)  \
	// reduction(+:sfx,sfy,sfm) 
	// #endif
	// for(jj=0; jj<ey3; jj++){
	// for(ii=0; ii<ex3; ii++){
    //     /*
    //     sum sf3 sm3
    //     */
    //     sfx += stpc->xx[jj][ii];
    //     sfy += stpc->yy[jj][ii];
    //     sfm += 0.0;
    // }
    // }
    // sf3->xx[0]=sfx;
    // sf3->yy[0]=sfy;
	// sm3[0]=sfm;
	


