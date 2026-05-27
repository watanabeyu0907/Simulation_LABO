void read_setting(char File[])
{
	FILE *fp;
	int ii;
	char line[1024];
	char *ctx;
	
	
	if((fp=fopen(File, "r")) == NULL) {
		printf("ERROR; can not open %s\n", File);
		exit(1);
	}
	
	for(ii=0; ii<29; ii++){
		fgets(line, sizeof(line), fp);
		strtok(line,",");
		switch (ii){
			case 0:
				para.lx = atof(strtok(NULL,","));
				break;
			case 1:
				para.ly = atof(strtok(NULL,","));
				break;
			case 2:
				para.lz = atof(strtok(NULL,","));
				break;
			case 3:
				para.wu = atof(strtok(NULL,","));
				break;
			case 4:
				para.ro = atof(strtok(NULL,","));
				break;
			case 5:
				para.mu = atof(strtok(NULL,","));
				break;
			case 6:
				para.Cr = atof(strtok(NULL,","));
				break;
			case 7:
				para.Ep = atof(strtok(NULL,","));
				break;
			case 8:
				para.nx = atoi(strtok(NULL,","));
				break;
			case 9:
				para.ny = atoi(strtok(NULL,","));
				break;
			case 10:
				para.nz = atoi(strtok(NULL,","));
				break;
			case 11:
				para.cT = atof(strtok(NULL,","));
				break;
			case 12:
				para.dT = atof(strtok(NULL,","));
				break;
				
				
			case 14:
				para.np=atoi(strtok(NULL,","));
				break;
			case 15:
				para.Dp=atof(strtok(NULL,","));
				break;
			case 16:
				para.Ds=atof(strtok(NULL,","));
				break;
			case 17:
				para.bt=atof(strtok(NULL,","));
				break;
			case 18:
				para.x0=atof(strtok(NULL,","));
				break;
			case 19:
				para.x1=atof(strtok(NULL,","));
				break;
			case 20:
				para.y0=atof(strtok(NULL,","));
				break;
			case 21:
				para.y1=atof(strtok(NULL,","));
				break;
			case 22:
				para.z0=atof(strtok(NULL,","));
				break;
			case 23:
				para.z1=atof(strtok(NULL,","));
				break;
			case 24:
				para.sg=atof(strtok(NULL,","));
				break;
			case 25:
				para.kn=atof(strtok(NULL,","));
				break;
			case 26:
				para.kt=atof(strtok(NULL,","));
				break;
			case 27:
				para.en=atof(strtok(NULL,","));
				break;
			case 28:
				para.et=atof(strtok(NULL,","));
				break;
				
		}
	}

	fclose(fp);

	para.Re = para.wu*para.lx/(para.mu/para.ro);
	para.dx = para.lx/para.nx;	
	para.dy = para.ly/para.ny;
	para.dz = para.lz/para.nz;
	
	para.idx = 1.0/para.dx;	
	para.idy = 1.0/para.dy;
	para.idz = 1.0/para.dz;
	para.idT = 1.0/para.dT;
	
	para.cx = para.lx/((1.05+para.Ds)*para.Dp);
	para.cy = para.ly/((1.05+para.Ds)*para.Dp);
	para.cz = para.lz/((1.05+para.Ds)*para.Dp);
	
	para.icx = para.lx/(double)para.cx;	
	para.icy = para.ly/(double)para.cy;
	para.icz = para.lz/(double)para.cz;
	
}

