/*----------------------------------------------------------------------------------

	2010/06/22 Tomoaki WATAMURA Hokkaido Univ.

-----------------------------------------------------------------------------------*/
# include <stdio.h>
# include <stdlib.h>
# include <string.h>
# include <time.h>
# include <math.h>

typedef struct{
	int sn;
	int fn;
	int xn;
	int yn;
	int xl;
	int yl;
	int xs;
	int ys;
	double xp;
	double yp;
} head;

typedef struct{
	double xx;
	double yy;
	double zz;
	double uu;
	double vv;
	double ww;
	double th;
	double di;
} vel;

void read0(char File[], head *);
void read1(char File[], head, vel *);
void write(char File[], head, vel *);
void calc1(int, head, vel *, vel *);

int main(int argc, char *argv[])
{  
	char ch, *tmp;
	char in[256], out[256]="track.csv", rootname[256];

	int count;
	int button[4]={0};
	int jj, kk;
	int snum=1, fnum=1;

	vel *idata, *odata;
	head para;

	para.xp=0;
	para.yp=0;
	
	if(argc>1){
		count=0;
		do{
			count++;
			tmp=argv[count];
			if(*argv[count]=='-'){
				ch=*(++tmp);
				switch(ch){
					case 'f':
						count++;
						if(argv[count]!=NULL){
							button[0]=1;
							strcpy(rootname, argv[count]);
							printf("  read parameter -f %s\n", rootname);
						}
						break;
					case 'S':
						count++;
						if(argv[count]!=NULL){
							button[1]=1;
							snum=atoi(argv[count]);
							printf("  read parameter -S %d\n", snum);
						}
						break;
					case 'N':
						count++;
						if(argv[count]!=NULL){
							fnum=atoi(argv[count]);
							printf("  read parameter -N %d\n", fnum);
						}
						break;
					case 'o':
						count++;
						if(argv[count]!=NULL){
							strcpy(out, argv[count]);
							printf("  read parameter -o %s\n", out);
						}
						break;
					
					default:
					puts("error on command line(1)");
					exit(0);
				}
			}
			else{
				puts("error on command line(2)");
				exit(0);
			}
		}while(count<argc-1);
	}
	else{
		puts("paticle_track.exe -f [rootname] -S [initial#] -N [# of files] -o [output]");
		puts("  -f  : rootname of csv file name");
		printf("  -S  : start file num  (default %d )\n", snum);
		printf("  -N  : num of files    (default %d )\n", fnum);
		printf("  -o  : output rootname (default %s)\n", out);
		exit(0);
	}
	puts("");
	if(button[0]==0) puts("input file root name of csv !");
	if(button[1]==0) puts("input initial number !");
	
	if(button[0]==0){
		puts("input input file name !");
		exit(-1);
	}
	else if(button[1]==0){
		puts("input initial number !");
		exit(-1);
	}
	puts("");
	
	para.sn=snum;
	para.fn=fnum;
	
	sprintf(in, "%s%06d.csv", rootname, snum);
	read0(in, &para);
	
	para.xn = 1;
	printf("num = %d\n", para.xn);

	idata=(vel *)malloc(para.xn*sizeof(vel));
	odata=(vel *)malloc(para.fn*sizeof(vel));
	
	
	
	snum=para.sn;
	
	puts("processing...");
	
	for(kk=0; kk<fnum; kk++, snum++){
		printf("kk=%d\n",kk);
		sprintf(in, "%s%06d.csv", rootname, snum);
		read1(in, para, idata);
		calc1(kk, para, idata, odata);
	}
	
	write(out, para, odata);
	
	free(idata);
	free(odata);
	
    return 0;
}	

void read0(char File[], head *para)
{
	FILE *fp;
	char line[1024000];


	if((fp=fopen(File,"r")) == NULL){
             printf("ERROR: can not read data number %s\n", File);
             exit(1);
	}
	
	fgets(line, sizeof(line), fp);
	fgets(line, sizeof(line), fp);
	strtok(line,",");
	para->xn=atoi(strtok(NULL,","));
	
	
	fclose(fp);
}

void read1(char File[], head para, vel *idata)
{
	FILE *fp;
	char line[10240];
	int kk;

	if((fp=fopen(File,"rb")) == NULL){
		printf("ERROR: can not read data number %s\n", File);
		exit(1);
	}
	printf("  reading : %s\n", File);
	
	fgets(line, sizeof(line), fp);
	fgets(line, sizeof(line), fp);
	fgets(line, sizeof(line), fp);
	
	for(kk=0; kk<para.xn; kk++){
		fgets(line, sizeof(line), fp);
		
		idata[kk].xx=atof(strtok(line,","));
		idata[kk].yy=atof(strtok(NULL,","));
		idata[kk].zz=atof(strtok(NULL,","));
		idata[kk].uu=atof(strtok(NULL,","));
		idata[kk].vv=atof(strtok(NULL,","));
		idata[kk].ww=atof(strtok(NULL,","));
		idata[kk].th=atof(strtok(NULL,","));
		idata[kk].di=atof(strtok(NULL,","));
	}
	
	fclose(fp);
	printf("  closed  : %s\n", File);	
}

void write(char File[], head para, vel *odata)
{
	FILE *fp;
	int jj;
	
	
	if((fp=fopen(File,"w")) == NULL){
             printf("ERROR: can not write %s\n", File);
			 exit(1);
	}
	printf("  writing : %s ...\n", File);
	
	fprintf(fp,"#dataformat, 5\n" );
	fprintf(fp,"#,%d\n", para.fn);
	fprintf(fp,"#timestep[-], ");
	fprintf(fp,"xx[m], yy[m], zz[m], uu[m/s], vv[m/s], ww[m/s],");
	fprintf(fp,"theta[rad], dia[m]\n");
	
	for(jj=0; jj<para.fn; jj++){				
		
		fprintf(fp, "%7d, ", jj );
		fprintf(fp, "%7.7lf, ", odata[jj].xx );
		fprintf(fp, "%7.7lf, ", odata[jj].yy );
		fprintf(fp, "%7.7lf, ", odata[jj].zz );
		fprintf(fp, "%7.7lf, ", odata[jj].uu );
		fprintf(fp, "%7.7lf, ", odata[jj].vv );
		fprintf(fp, "%7.7lf, ", odata[jj].ww );
		fprintf(fp, "%7.7lf, ", odata[jj].th );
		fprintf(fp, "%7.7lf, ", odata[jj].di );
		fprintf(fp, "\n");
		
	}
	
	fclose(fp);
}

void calc1(int kk, head para, vel *idata, vel *odata)
{
	int jj;
	
	for(jj=0; jj<para.yn; jj++){
		odata[kk].xx=idata[0].xx;
		odata[kk].yy=idata[0].yy;
		odata[kk].zz=idata[0].zz;
		odata[kk].uu=idata[0].uu;
		odata[kk].vv=idata[0].vv;
		odata[kk].ww=idata[0].ww;
		odata[kk].th=idata[0].th;
		odata[kk].di=idata[0].di;
	}
	
}

