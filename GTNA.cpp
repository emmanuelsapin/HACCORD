#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <stdbool.h>
#include <string.h>

#define NCHR 23
#define NSNPPERCHR 26230
// constantes reprises du gros programme
#define MAXPOP 435188
#define MAXSNP 330005

// genome[individu][chr][snp]  avec individu = 0 ou 1, chr = 1..22, snp = 0..NSNPPERCHR-1
// on code le génotype comme dans ton programme: 0,1,2,3
int genome[2][NCHR][NSNPPERCHR];
unsigned char * genomes[23];
int nbsnpperchr[23];
bool printdetail = false; // Variable globale pour les messages de débogage détaillés

// MAF[snp][chr] comme dans le gros programme
int MAF[NSNPPERCHR][NCHR];

// accumulateurs par chromosome
double pihatagainstallchr[NCHR][2];
double pihat2againstallchr[NCHR];

void init_arrays()
{
    for (int ind = 0; ind < 2; ind++) {
        for (int chr = 0; chr < NCHR; chr++) {
            for (int snp = 0; snp < NSNPPERCHR; snp++) {
                genome[ind][chr][snp] = -1; // valeur manquante
            }
        }
    }
    for (int chr = 0; chr < NCHR; chr++) {
        nbsnpperchr[chr] = 0;
    }
    for (int chr = 0; chr < NCHR; chr++) {
        for (int snp = 0; snp < NSNPPERCHR; snp++) {
            MAF[snp][chr] = 0;
        }
    }
    for (int chr = 0; chr < NCHR; chr++) {
        pihatagainstallchr[chr][0] = 0.0;
        pihatagainstallchr[chr][1] = 0.0;
        pihat2againstallchr[chr]   = 0.0;
    }
}

int readgenomelocal(int chr,int run,int step,unsigned char * gentomodify)
{	printf("chr=%d, run=%d, step=%d\n",chr,run,step);
	FILE * fileresult;
	char pathfile[200];
	char number[100];	
	if (step==0)
	{	strcpy(pathfile,"/pl/active/KellerLab/Emmanuel/pedofUKBphased/caucasians/435187/pedfile123chr.chr");
		sprintf(number, "%d", chr);
		strcat(pathfile,number);
		strcat(pathfile,".ped2.bin");
	} else if (step!=4)
	{	strcpy(pathfile,"/pl/active/KellerLab/Emmanuel/correctUKB/run");
		sprintf(number, "%d", run); 
		strcat(pathfile,number);
		strcat(pathfile,"correctedround");
		sprintf(number, "%d", step);
		strcat(pathfile,number);
		strcat(pathfile,"chr"); 
		sprintf(number, "%d", chr);
		strcat(pathfile,number);
		strcat(pathfile,".bin"); 
	} else 
	{	if (chr>1 ) 
		{	strcpy(pathfile,"/pl/active/KellerLab/Emmanuel/correctphaseerrorbasedonrelative/CHR");
			sprintf(number, "%d", chr);
			strcat(pathfile,number); 
			strcat(pathfile,".bin"); 
		} else 
		{	strcpy(pathfile,"/pl/active/KellerLab/Emmanuel/correctUKB/run");
			sprintf(number, "%d", run);
			strcat(pathfile,number);
			strcat(pathfile,"correctedround");
			sprintf(number, "%d", 1000);
			strcat(pathfile,number);
			strcat(pathfile,"chr");
			sprintf(number, "%d", chr);
			strcat(pathfile,number);
			strcat(pathfile,".bin"); 
		}
	}
	
	
	
	
	;	
//	if (printdetail)
		//printf("file genome %s\n",pathfile);
	if ((fileresult = fopen(pathfile, "rb")) == NULL) 
	{	if (printdetail) printf("file %s is not found\n",pathfile);		
		chr=437;
	} else 
	{	//printf("file %s opened\n",pathfile);
		uint64_t lSize;
		
	  // obtain file size:
		fseek (fileresult , 0 , SEEK_END);
		lSize = ftell (fileresult);
	//	printf("Size of file %lu\n", lSize);
		rewind (fileresult);
	  // allocate memory to contain the whole file:
	  // copy the file into the buffer:
		size_t result=fread (gentomodify,1,lSize,fileresult);
		fclose(fileresult);
	};
	return (0);
}

/**
 * Lecture d'un fichier genomeoffpss[0] texte, format:
 *   chr snp value
 * et remplissage de genome[indiv][chr][snp].
 */
void readGenomeFile(const char *path, int indiv)
{
    FILE *f = fopen(path, "r");
    if (!f) {
        perror("Erreur ouverture fichier genome");
        exit(1);
    }

    int chr, snp, val;
    long long lignes = 0;
    
    // Compteurs par chromosome pour CHom, Het, RHom
    int count_chr[NCHR][3] = {{0}}; // [chr][0=CHom, 1=Het, 2=RHom]
    
    while (1) {
        int r = fscanf(f, "%d %d %d", &chr, &snp, &val);
        if (r == EOF) break;
        if (r != 3) {
            // ligne mal formée: on saute
            int c;
            while ((c = fgetc(f)) != '\n' && c != EOF) {}
            continue;
        }
        if (chr < 1 || chr >= NCHR) continue;
        if (snp < 0 || snp >= NSNPPERCHR) continue;
        if (val < 0 || val > 3) continue; // adapte si tu as un code manquant différent

        genome[indiv][chr][snp] = val;
        if (snp + 1 > nbsnpperchr[chr]) {
            nbsnpperchr[chr] = snp + 1;
        }
        
        // Compter par catégorie : 0=CHom, 1=Het, 2=Het, 3=RHom
        if (val == 0) {
            count_chr[chr][0]++; // CHom
        } else if (val == 1 || val == 2) {
            count_chr[chr][1]++; // Het
        } else if (val == 3) {
            count_chr[chr][2]++; // RHom
        }
        
        lignes++;
    }

    fclose(f);
    printf("Lu %lld lignes dans %s pour individu %d\n", lignes, path, indiv);
    
    // Afficher le nombre de SNPs par catégorie pour chaque chromosome
    printf("Répartition des SNPs par chromosome pour individu %d:\n", indiv);
    for (int c = 1; c < NCHR; c++) {
        int total_chr = count_chr[c][0] + count_chr[c][1] + count_chr[c][2];
        if (total_chr > 0) {
            printf("  CHR%2d: CHom=%d, Het=%d, RHom=%d (Total=%d)\n", 
                   c, count_chr[c][0], count_chr[c][1], count_chr[c][2], total_chr);
        }
    }
}

/**
 * Lecture du fichier MAF.txt et remplissage de MAF[snp][chr].
 * Format supposé: chr snp MAF
 */
void readMAF(const char *mafPath)
{
    FILE *MAFfile = fopen(mafPath, "r");
    if (!MAFfile) {
        perror("Erreur ouverture MAF.txt");
        exit(1);
    }

    int chr, snp, val;
    long long lignes = 0;
    
    // Compteurs pour calculer les moyennes
    long long sum_maf_per_chr[NCHR] = {0};
    int count_snp_per_chr[NCHR] = {0};
    long long sum_maf_total = 0;
    int count_snp_total = 0;
    
    while (fscanf(MAFfile, "%d %d %d", &chr, &snp, &val) == 3) {
        if (chr >= 0 && chr < NCHR &&
            snp >= 0 && snp < NSNPPERCHR) {
          //  val=(val>MAXPOP)?(2*MAXPOP-val):val;
            
            MAF[snp][chr] = val;
            sum_maf_per_chr[chr] += val;
            count_snp_per_chr[chr]++; 
            sum_maf_total += val;
            count_snp_total++;
        }
        lignes++;
    }
    fclose(MAFfile); 
    printf("Lu %lld lignes dans %s\n", lignes, mafPath);
    
    // Afficher la moyenne par chromosome
    printf("\nMoyenne MAF par chromosome:\n");
    for (int c = 1; c < 23; c++) {
        if (count_snp_per_chr[c] > 0) {
            double avg_maf = (double)sum_maf_per_chr[c] / count_snp_per_chr[c]/MAXPOP/2;
            printf("  Chromosome %2d: %.6f (sur %d SNPs)\n", c, avg_maf, count_snp_per_chr[c]);
        }
    }
    
    // Afficher la moyenne totale
    if (count_snp_total > 0) {
        double avg_maf_total = (double)sum_maf_total / count_snp_total;
        printf("\nMoyenne MAF totale: %.6f (sur %d SNPs)\n", avg_maf_total, count_snp_total);
    }
}


/**
 * Calcule, pour chaque couple (cat0, cat1) de génotypes (CHom/Het/RHom x CHom/Het/RHom),
 * les deux pihat pondérés (comme dans calculatepihat original).
 *
 * cat : 0 = CHom, 1 = Het, 2 = RHom.
 *
 * Résultat :
 *   pihat1[3][3], pihat2[3][3]
 *   nsnps[3][3] : nombre de SNPs dans chaque catégorie
 * 
 * debug_mode : 0 = normal, 1 = utiliser genome[0] deux fois, 2 = genome[0] + valeurs aléatoires, 3 = utiliser genome[1] deux fois
 */
int calcultpihatrow(int mode)
{
    double pihat1loc1 = 0.0;
    double pihat1loc2 = 0.0;
    double pihat1loc3 = 0.0;
    double pihat1loc4 = 0.0;
    double pihat1loc5 = 0.0;
    double pihat2loc = 0.0;
    int count_valid_snps = 0;
    
    for (int chrtemp1 = 1; chrtemp1 < 23; chrtemp1++)
    {
        if (nbsnpperchr[chrtemp1] <= 0) continue; // Vérifier que le chromosome a des SNPs
        
        for (int snp = 0; snp < nbsnpperchr[chrtemp1]; snp++)
        {
            // Vérifier que les indices sont valides
            if (snp < 0 || snp >= NSNPPERCHR) continue;
            if (chrtemp1 < 0 || chrtemp1 >= NCHR) continue;
            
            float maffloat = 1.0 * MAF[snp][chrtemp1] / MAXPOP / 2.0;
            
            // Vérifier que les génomes sont valides
            int snpvalue0 = genome[0][chrtemp1][snp];
            int snpvalue1;
            
            if (mode==0) snpvalue1 = genome[1][chrtemp1][snp]; 
            if (mode==1) snpvalue1 = genome[0][chrtemp1][snp]; // 0, 1, 2, ou 3
            if (mode==2) 
            {snpvalue1=genome[1][chrtemp1][snp];
                snpvalue0=snpvalue1;
            };
            
            if (snpvalue0 < 0 || snpvalue0 > 3) continue; // Skip missing or invalid
            if (snpvalue1 < 0 || snpvalue1 > 3) continue; // Skip missing or invalid
            
            // CORRECTION: snpvalue0%1 est toujours 0, utiliser &1 pour le bit de poids faible
            double sumHsnpvalue0 = (snpvalue0 & 1) + (snpvalue0 >> 1);
            double sumHsnpvalue1 = (snpvalue1 & 1) + (snpvalue1 >> 1);
            
            // Vérifier division par zéro
            double denominator1 = maffloat * (1.0 - maffloat);
            double denominator2 =  2.0*maffloat * (1.0 - maffloat);
            double denominator3 =  4.0*maffloat * (1.0 - maffloat);
            double denominator4 =  8.0*maffloat * (1.0 - maffloat);
            double denominator5 =  16.0*maffloat * (1.0 - maffloat);
        //    if (denominator == 0.0 || maffloat <= 0.0 || maffloat >= 1.0) continue;
            
            pihat1loc1 = pihat1loc1 + (sumHsnpvalue0 - 2.0 * maffloat) * (sumHsnpvalue1 - 2.0 * maffloat) / denominator1;
            pihat1loc2 = pihat1loc2 + (sumHsnpvalue0 - 2.0 * maffloat) * (sumHsnpvalue1 - 2.0 * maffloat) / denominator2;
            pihat1loc3 = pihat1loc3 + (sumHsnpvalue0 - 2.0 * maffloat) * (sumHsnpvalue1 - 2.0 * maffloat) / denominator3;
            pihat1loc4 = pihat1loc4 + (sumHsnpvalue0 - 2.0 * maffloat) * (sumHsnpvalue1 - 2.0 * maffloat) / denominator4;
            pihat1loc5 = pihat1loc5 + (sumHsnpvalue0 - 2.0 * maffloat) * (sumHsnpvalue1 - 2.0 * maffloat) / denominator5;
            count_valid_snps++;
        }
    }
    
    // Normaliser par le nombre de SNPs valides traités, pas MAXSNP
    if (count_valid_snps > 0) {
        double pihat1_normalized1 = pihat1loc1 / count_valid_snps;
        double pihat1_normalized2 = pihat1loc2 / count_valid_snps;
        double pihat1_normalized3 = pihat1loc3 / count_valid_snps;
        double pihat1_normalized4 = pihat1loc4 / count_valid_snps;
        double pihat1_normalized5 = pihat1loc5 / count_valid_snps;
        printf("pihat1locsum = %.10f; pihat1 (normalisé par %d SNPs) = %.10f or  %.10f or %.10f  or %.10f or %.10f\n", 
               pihat1loc1, count_valid_snps, pihat1_normalized1,pihat1_normalized2,pihat1_normalized3,pihat1_normalized4,pihat1_normalized5);
    } else {
        printf("Aucun SNP valide trouvé pour le calcul\n");
    }
    
    return 0;
}

 void calculatepihat(double pihat1[3][3], double pihat2[3][3], int nsnps[3][3], int debug_mode)
{
    // initialisation
    for (int c0 = 0; c0 < 3; ++c0)
        for (int c1 = 0; c1 < 3; ++c1) {
            pihat1[c0][c1] = pihat2[c0][c1] = 0.0;
            nsnps[c0][c1] = 0;
        }

    double sum1[3][3] = {{0.0}};
    double sum2[3][3] = {{0.0}};
        double pihat1loc=0;
        double pihat2loc=0;
    for (int chrtemp1 = 1; chrtemp1 < 23; chrtemp1++)
    {
        for (int snp = 0; snp < nbsnpperchr[chrtemp1]; snp++)
        { 
            // Déterminer si on doit afficher les messages de débogage (seulement premier SNP du premier chromosome)
            bool debug_this_snp = (chrtemp1 == 1 && snp == 0);
            
            float maffloat = 1.0 * MAF[snp][chrtemp1] / MAXPOP / 2.0;

            int snpvalue0;
            if (debug_mode == 3) {
                // Mode 3: utiliser genome[1] deux fois (pour p2 avec lui-même)
                snpvalue0 = genome[1][chrtemp1][snp];
            } else {
                // Mode 0, 1, 2: utiliser genome[0]
                snpvalue0 = genome[0][chrtemp1][snp];
            }
            if (snpvalue0 < 0) continue; // manquant

            int parent0indiv0 = (snpvalue0 >> 1);
            int parent1indiv0 = (snpvalue0 & 1);

            float pcontribu10 = ((parent0indiv0) - maffloat);
            float pcontribu11 = ((parent1indiv0) - maffloat);
            float maffloatdiviseur =  maffloat * (1.0 - maffloat );
            if (maffloatdiviseur == 0.0f) {
                if (debug_this_snp) {
                    printf("DEBUG CHR%d SNP%d: maffloatdiviseur == 0, skip (MAF[snp][chr]=%d, maffloat=%.8f)\n", 
                           chrtemp1, snp, MAF[snp][chrtemp1], maffloat);
                }
                continue;
            }

            float p2contribu11[3];
            float maffloatsquare = maffloat * maffloat * 2.0f;

            int sumP0 = parent0indiv0 + parent1indiv0;
            if (sumP0 == 0)
            {
                p2contribu11[0] = (0 - 2.0f * maffloat * maffloat) / 4.0f / maffloatdiviseur / maffloatdiviseur *
                                   (-maffloatsquare);
                p2contribu11[1] = (0 - 2.0f * maffloat * maffloat) / 4.0f / maffloatdiviseur / maffloatdiviseur *
                                   (2.0f * maffloat - maffloatsquare);
                p2contribu11[2] = (0 - 2.0f * maffloat * maffloat) / 4.0f / maffloatdiviseur / maffloatdiviseur *
                                   (4.0f * maffloat - 2.0f - maffloatsquare);
            }
            else if (sumP0 == 1)
            {
                p2contribu11[0] = (2.0f * maffloat - 2.0f * maffloat * maffloat) / 4.0f / maffloatdiviseur / maffloatdiviseur *
                                   (-maffloatsquare);
                p2contribu11[1] = (2.0f * maffloat - 2.0f * maffloat * maffloat) / 4.0f / maffloatdiviseur / maffloatdiviseur *
                                   (2.0f * maffloat - maffloatsquare);
                p2contribu11[2] = (2.0f * maffloat - 2.0f * maffloat * maffloat) / 4.0f / maffloatdiviseur / maffloatdiviseur *
                                   (4.0f * maffloat - 2.0f - maffloatsquare);
            }
            else if (sumP0 == 2)
            {
                p2contribu11[0] = (4.0f * maffloat - 2.0f - 2.0f * maffloat * maffloat) / 4.0f / maffloatdiviseur / maffloatdiviseur *
                                   (-maffloatsquare);
                p2contribu11[1] = (4.0f * maffloat - 2.0f - 2.0f * maffloat * maffloat) / 4.0f / maffloatdiviseur / maffloatdiviseur *
                                   (2.0f * maffloat - maffloatsquare);
                p2contribu11[2] = (4.0f * maffloat - 2.0f - 2.0f * maffloat * maffloat) / 4.0f / maffloatdiviseur / maffloatdiviseur *
                                   (4.0f * maffloat - 2.0f - maffloatsquare);
            }

            float tabpihatcontri[3][2];
            tabpihatcontri[0][0] = pcontribu10 * (-maffloat) * 2.0f / maffloatdiviseur;
            tabpihatcontri[1][0] = pcontribu10 * (1.0f - maffloat * 2.0f) / maffloatdiviseur;
            tabpihatcontri[2][0] = pcontribu10 * (2.0f - maffloat * 2.0f) / maffloatdiviseur;
            tabpihatcontri[0][1] = pcontribu11 * (-maffloat) * 2.0f / maffloatdiviseur;
            tabpihatcontri[1][1] = pcontribu11 * (1.0f - maffloat * 2.0f) / maffloatdiviseur;
            tabpihatcontri[2][1] = pcontribu11 * (2.0f - maffloat * 2.0f) / maffloatdiviseur;

            int snpvalue1;
            if (debug_mode == 1) {
                // Mode 1: utiliser genome[0] deux fois
                snpvalue1 = genome[0][chrtemp1][snp];
            } else if (debug_mode == 2) {
                // Mode 2: utiliser genome[0] + valeurs aléatoires entre 0 et 3
                snpvalue1 = rand() % 4; // 0, 1, 2, ou 3
            } else if (debug_mode == 3) {
                // Mode 3: utiliser genome[1] deux fois
                snpvalue1 = genome[1][chrtemp1][snp];
            } else {
                // Mode 0: normal
                snpvalue1 = genome[1][chrtemp1][snp];
            }
            
            if (snpvalue1 < 0) {
                if (debug_this_snp) {
                    printf("DEBUG CHR%d SNP%d: snpvalue1 < 0 (manquant), skip\n", chrtemp1, snp);
                }
                continue;
            }

            // CORRECTION: Utiliser la même convention d'extraction que pour individu 0
            // (était inversé avant: parent0indiv1 = (snpvalue1 & 1), parent1indiv1 = (snpvalue1 >> 1))
            int parent0indiv1 = (snpvalue1 >> 1);  // Même convention que pour individu 0
            int parent1indiv1 = (snpvalue1 & 1);   // Même convention que pour individu 0
            int sumhap = parent0indiv1 + parent1indiv1;

            // Catégories génotypiques : 0 = CHom, 1 = Het, 2 = RHom
            int cat0 = sumP0;   // 0,1,2
            int cat1 = sumhap;  // 0,1,2

            if (cat0 < 0 || cat0 > 2 || cat1 < 0 || cat1 > 2) {
                if (debug_this_snp) {
                    printf("DEBUG CHR%d SNP%d: cat0=%d ou cat1=%d hors limites, skip\n", 
                           chrtemp1, snp, cat0, cat1);
                }
                continue;
            }

            // Contribution pihat1 = somme des deux composantes
            double contrib1 = tabpihatcontri[sumhap][0] + tabpihatcontri[sumhap][1];
            double contrib2 = p2contribu11[sumhap];

            // Messages de débogage pour le premier SNP du premier chromosome
            if (debug_this_snp) {
                printf("\n========== DEBUG CHR%d SNP%d ==========\n", chrtemp1, snp);
                printf("  MAF[snp][chr] = %d\n", MAF[snp][chrtemp1]);
                printf("  maffloat = %.10f (MAF / MAXPOP / 2.0 = %d / %d / 2.0)\n", 
                       maffloat, MAF[snp][chrtemp1], MAXPOP);
                printf("  maffloatdiviseur = %.10f\n", maffloatdiviseur);
                printf("  maffloatsquare = %.10f\n", maffloatsquare);
                printf("  snpvalue0 = %d (individu 0)\n", snpvalue0);
                printf("    parent0indiv0 = (snpvalue0 >> 1) = %d >> 1 = %d\n", snpvalue0, parent0indiv0);
                printf("    parent1indiv0 = (snpvalue0 & 1) = %d & 1 = %d\n", snpvalue0, parent1indiv0);
                printf("    sumP0 = %d + %d = %d (cat0)\n", parent0indiv0, parent1indiv0, sumP0);
                printf("  snpvalue1 = %d (individu 1)\n", snpvalue1);
                printf("    parent0indiv1 = (snpvalue1 >> 1) = %d >> 1 = %d\n", snpvalue1, parent0indiv1);
                printf("    parent1indiv1 = (snpvalue1 & 1) = %d & 1 = %d\n", snpvalue1, parent1indiv1);
                printf("    sumhap = %d + %d = %d (cat1)\n", parent0indiv1, parent1indiv1, sumhap);
                printf("  pcontribu10 = (parent0indiv0 - maffloat) = (%d - %.10f) = %.10f\n", 
                       parent0indiv0, maffloat, pcontribu10);
                printf("  pcontribu11 = (parent1indiv0 - maffloat) = (%d - %.10f) = %.10f\n", 
                       parent1indiv0, maffloat, pcontribu11);
                printf("  p2contribu11[0] = %.10f\n", p2contribu11[0]);
                printf("  p2contribu11[1] = %.10f\n", p2contribu11[1]);
                printf("  p2contribu11[2] = %.10f\n", p2contribu11[2]);
                printf("  tabpihatcontri[0][0] = %.10f\n", tabpihatcontri[0][0]);
                printf("  tabpihatcontri[1][0] = %.10f\n", tabpihatcontri[1][0]);
                printf("  tabpihatcontri[2][0] = %.10f\n", tabpihatcontri[2][0]);
                printf("  tabpihatcontri[0][1] = %.10f\n", tabpihatcontri[0][1]);
                printf("  tabpihatcontri[1][1] = %.10f\n", tabpihatcontri[1][1]);
                printf("  tabpihatcontri[2][1] = %.10f\n", tabpihatcontri[2][1]);
                printf("  cat0 = %d, cat1 = %d\n", cat0, cat1);
                printf("  contrib1 = tabpihatcontri[%d][0] + tabpihatcontri[%d][1] = %.10f + %.10f = %.10f\n",
                       sumhap, sumhap, tabpihatcontri[sumhap][0], tabpihatcontri[sumhap][1], contrib1);
                printf("  contrib2 = p2contribu11[%d] = %.10f\n", sumhap, contrib2);
                printf("  sum1[%d][%d] avant = %.10f, après = %.10f\n", 
                       cat0, cat1, sum1[cat0][cat1], sum1[cat0][cat1] + contrib1);
                printf("  sum2[%d][%d] avant = %.10f, après = %.10f\n", 
                       cat0, cat1, sum2[cat0][cat1], sum2[cat0][cat1] + contrib2);
                printf("  nsnps[%d][%d] avant = %d, après = %d\n", 
                       cat0, cat1, nsnps[cat0][cat1], nsnps[cat0][cat1] + 1);
                printf("========================================\n\n");
            }

            // Compter le SNP dans cette catégorie
            nsnps[cat0][cat1]++;

            sum1[cat0][cat1] += contrib1;
            sum2[cat0][cat1] += contrib2;
            pihat1loc=pihat1loc+contrib1;
            pihat2loc=pihat2loc+contrib2;
        }
    }
    pihat1loc=pihat1loc/(2.0*MAXSNP);
    pihat2loc=pihat2loc/(double)MAXSNP;
    printf("pihat1 = %f, pihat2 = %f\n", pihat1loc, pihat2loc);
    // Message de débogage global
    printf("\n========== DEBUG GLOBAL: RÉSUMÉ AVANT NORMALISATION ==========\n");
    int total_nsnps = 0;
    double total_sum1 = 0.0;
    double total_sum2 = 0.0;
    for (int c0 = 0; c0 < 3; ++c0) {
        for (int c1 = 0; c1 < 3; ++c1) {
            total_nsnps += nsnps[c0][c1];
            total_sum1 += sum1[c0][c1];
            total_sum2 += sum2[c0][c1];
        }
    }
    printf("  Total SNPs traités: %d\n", total_nsnps);
    printf("  Total sum1 (toutes catégories): %.10f\n", total_sum1);
    printf("  Total sum2 (toutes catégories): %.10f\n", total_sum2);
    printf("  MAXSNP utilisé pour normalisation: %d\n", MAXSNP);
    printf("  Facteur de normalisation pihat1: 2.0 * MAXSNP = %.1f\n", 2.0 * MAXSNP);
    printf("  Facteur de normalisation pihat2: MAXSNP = %d\n", MAXSNP);
    printf("  Pihat1 global attendu (après normalisation): %.10f\n", total_sum1 / (2.0 * MAXSNP));
    printf("  Pihat2 global attendu (après normalisation): %.10f\n", total_sum2 / (double)MAXSNP);
    printf("  Répartition des SNPs par catégorie:\n");
    for (int c0 = 0; c0 < 3; ++c0) {
        for (int c1 = 0; c1 < 3; ++c1) {
            if (nsnps[c0][c1] > 0) {
                printf("    nsnps[%d][%d] = %d (%.2f%%)\n", c0, c1, nsnps[c0][c1], 
                       100.0 * nsnps[c0][c1] / (double)total_nsnps);
            }
        }
    }
    printf("==============================================================\n\n");

    // normalisation par MAXSNP (comme dans le code original)
    printf("\n========== DEBUG: SOMMES AVANT NORMALISATION ==========\n");
    for (int c0 = 0; c0 < 3; ++c0)
    {
        for (int c1 = 0; c1 < 3; ++c1)
        { 
            printf("  sum1[%d][%d] = %.10f, sum2[%d][%d] = %.10f, nsnps[%d][%d] = %d\n",
                   c0, c1, sum1[c0][c1], c0, c1, sum2[c0][c1], c0, c1, nsnps[c0][c1]);
            pihat1[c0][c1] = sum1[c0][c1] / (2.0 * MAXSNP);
            pihat2[c0][c1] = sum2[c0][c1] / (double)MAXSNP;
        }
    }
    printf("  MAXSNP = %d\n", MAXSNP);
    printf("  Normalisation: pihat1 = sum1 / (2.0 * MAXSNP), pihat2 = sum2 / MAXSNP\n");
    printf("\n========== DEBUG: PIHAT APRÈS NORMALISATION ==========\n");
    for (int c0 = 0; c0 < 3; ++c0)
    {
        for (int c1 = 0; c1 < 3; ++c1)
        { 
            printf("  pihat1[%d][%d] = %.10f, pihat2[%d][%d] = %.10f\n",
                   c0, c1, pihat1[c0][c1], c0, c1, pihat2[c0][c1]);
        }
    }
    printf("======================================================\n\n");
}


void calculatepihatbetweenhap(double pihat00[3][3],double pihat01[3][3],double pihat10[3][3],double pihat11[3][3],int nsnps[3][3])
{
    // initialisation
    for (int c0 = 0; c0 < 3; ++c0)
        for (int c1 = 0; c1 < 3; ++c1) { 
            pihat00[c0][c1] = pihat01[c0][c1] = pihat10[c0][c1] = pihat11[c0][c1] =  0.0;
            nsnps[c0][c1] = 0;
        } 
    double pihat11loc=0;
    double pihat12loc=0;
    double pihat21loc=0;
    double pihat22loc=0;
    
    for (int chrtemp1 = 1; chrtemp1 < 23; chrtemp1++)
    {
        for (int snp = 0; snp < nbsnpperchr[chrtemp1]; snp++)
        { 
            // Déterminer si on doit afficher les messages de débogage (seulement premier SNP du premier chromosome)
            bool debug_this_snp = (chrtemp1 == 1 && snp == 0);
            
            float maffloat = 1.0 * MAF[snp][chrtemp1] / MAXPOP / 2.0;

            int snpvalue0;
            snpvalue0 = genome[0][chrtemp1][snp];
            
            int parent0indiv0 = (snpvalue0 >> 1);
            int parent1indiv0 = (snpvalue0 & 1);
            int cat0 = parent0indiv0 + parent1indiv0;   
            float pcontribu10 = ((parent0indiv0) - maffloat);
            float pcontribu11 = ((parent1indiv0) - maffloat);
            float maffloatdiviseur =  maffloat * (1.0 - maffloat );
           

            float p2contribu11[3];
            float maffloatsquare = maffloat * maffloat * 2.0f;

           
            float tabpihatcontri[3][2];
            tabpihatcontri[0][0] = pcontribu10 * (-maffloat)  / maffloatdiviseur;
            tabpihatcontri[1][0] = pcontribu10 * (1.0f - maffloat ) / maffloatdiviseur;
            tabpihatcontri[0][1] = pcontribu11 * (-maffloat)   / maffloatdiviseur;
            tabpihatcontri[1][1] = pcontribu11 * (1.0f - maffloat  ) / maffloatdiviseur;
          
            int snpvalue1 = genome[1][chrtemp1][snp];
            int parent0indiv1 = (snpvalue1 >> 1);
            int parent1indiv1 = (snpvalue1 & 1);
            int cat1 = parent0indiv1 + parent1indiv1;
            
           
           
            double contrib00 = (parent0indiv0 - maffloat) * (parent0indiv1 - maffloat ) / maffloatdiviseur;
            double contrib01 =  (parent0indiv0 - maffloat) * (parent1indiv1 - maffloat ) / maffloatdiviseur;
            double contrib10 = (parent1indiv0 - maffloat) * (parent0indiv1 - maffloat ) / maffloatdiviseur;
            double contrib11 = (parent1indiv0 - maffloat) * (parent1indiv1 - maffloat ) / maffloatdiviseur;   // Contribution pihat1 = somme des deux composantes

            // Messages de débogage pour le premier SNP du premier chromosome
           

            // Compter le SNP dans cette catégorie
            nsnps[cat0][cat1]++;

            pihat00[cat0][cat1] += contrib00;
            pihat01[cat0][cat1] += contrib01;
            pihat10[cat0][cat1] += contrib10;
            pihat11[cat0][cat1] += contrib11;
           
        }
    }
   
   
    int c = 0;
    double total_sum1 = 0.0;
    double total_sum2 = 0.0;
    int total_nsnps=0;
    for (int c0 = 0; c0 < 3; ++c0) {
        for (int c1 = 0; c1 < 3; ++c1) {
            total_nsnps += nsnps[c0][c1];
        }
    }
    for (int c0 = 0; c0 < 3; ++c0) 
    {   for (int c1 = 0; c1 < 3; ++c1) 
        {   pihat00[c0][c1] = pihat00[c0][c1] / (2.0*total_nsnps);
            pihat01[c0][c1] = pihat01[c0][c1] / (2.0*total_nsnps);
            pihat10[c0][c1] = pihat10[c0][c1] / (2.0*total_nsnps);
            pihat11[c0][c1] = pihat11[c0][c1] / (2.0*total_nsnps);
        }
    }

   
    
    
    
}


int main(int argc, char *argv[])
{   
    
    if (argc < 13) {
        fprintf(stderr, "Usage: %s genome1.txt genome2.txt MAF.txt numtrio UKBID1 UKBID2 ID1 ID2 age1 age2 type outfile\n", argv[0]);
        return 1;
    }
    nbsnpperchr[0]=330005;
	nbsnpperchr[1]=26229;
	
	nbsnpperchr[2]=26210;nbsnpperchr[3]=22209;nbsnpperchr[4]=20690;nbsnpperchr[5]=19027;nbsnpperchr[6]=18418;nbsnpperchr[7]=18367;nbsnpperchr[8]=16283;nbsnpperchr[9]=14990;
	nbsnpperchr[10]=16494;nbsnpperchr[11]=15818;nbsnpperchr[12]=16008;nbsnpperchr[13]=11510;nbsnpperchr[14]=10804;nbsnpperchr[15]=10884;nbsnpperchr[16]=12195;
	nbsnpperchr[17]=11486;nbsnpperchr[18]=10222;nbsnpperchr[19]=9806;nbsnpperchr[20]=8985;nbsnpperchr[21]=5227;nbsnpperchr[22]=5882;
	
    // Charger les génomes depuis les fichiers binaires pour vérification MAF
    for(int chrtemp1 = 1; chrtemp1 < 23; chrtemp1++) {
      //  genomes[chrtemp1] = (unsigned char*) calloc((unsigned long long) (1+nbsnpperchr[chrtemp1]/4)*MAXPOP, sizeof(char));
       // readgenomelocal(chrtemp1, 0, 4, genomes[chrtemp1]);
    }
    
    const char *path1   = argv[1];
    const char *path2   = argv[2];
    const char *pathMAF = argv[3];

    int numtrio = atoi(argv[4]);
    int ukbid1  = atoi(argv[5]);
    int ukbid2  = atoi(argv[6]);
    int id1     = atoi(argv[7]);
    int id2     = atoi(argv[8]);
    int age1    = atoi(argv[9]);
    int age2    = atoi(argv[10]);
    int type    = atoi(argv[11]);
    const char *outPath = argv[12];

    init_arrays();
    readGenomeFile(path1, 0);
    readGenomeFile(path2, 1);
    readMAF(pathMAF);

    // Vérifier que les génotypes homozygotes de UKBID1 correspondent entre path1 et genomes
   // verifyHomozygousGenotypes(path1, ukbid1, id1);
   // verifyHomozygousGenotypes(path2, ukbid2, id2);

    // Vérifier la MAF en comparant avec les données réelles
   // verifyMAF(10000); // Échantillonner 10000 individus pour la vérification (0 = tous)

    // Initialiser le générateur aléatoire pour le mode de débogage 2
    srand(42); // Graine fixe pour reproductibilité
   // calcultpihatrow(0);
    //calcultpihatrow(1);
    //calcultpihatrow(2);
    // Exécuter calculatepihat trois fois : p1 avec lui-même, p2 avec lui-même, puis p1 et p2
    double p1[3][3], p2[3][3];
    int nsnps[3][3];
    calculatepihat(p1, p2, nsnps, 0);
    double pihat00[3][3], pihat01[3][3], pihat10[3][3], pihat11[3][3];  

    calculatepihatbetweenhap(pihat00,pihat01,pihat10,pihat11,nsnps);    
    double p1_PLINK[3][3], p2_PLINK[3][3];
    int nsnps_PLINK[3][3];
    double pihat_global_PLINK = 0.0;
   // calculatepihatPLINK(&pihat_global_PLINK, p1_PLINK, p2_PLINK, nsnps_PLINK);
    
    // Afficher les résultats PLINK
    
    
    // Calculer le pihat global de la méthode originale
    double P1_original = 0.0, P2_original = 0.0;
    double P1_PLINK = 0.0, P2_PLINK = 0.0;
    for (int c0 = 0; c0 < 3; ++c0) 
     for (int c1 = 0; c1 < 3; ++c1) {
            P1_original += p1[c0][c1];
            P2_original += p2[c0][c1];
         }
    
    
   
    // Pihat globaux = somme des 9 cellules (utiliser les résultats du mode normal)
    double P1 = P1_original;
    double P2 = P2_original;

    FILE *out = fopen(outPath, "a");
    if (!out) {
        perror("Erreur ouverture fichier sortie");
        return 1;
    }

    // Ligne: numtrio UKBID1 UKBID2 ID1 ID2 age1 age2 Pihat 9*pihat Pihat2 9*pihat2 9*nsnps type
    fprintf(out, "%d %d %d %d %d %d %d ", numtrio, ukbid1, ukbid2, id1, id2, age1, age2);
    fprintf(out, "%.6f ", P1);
    for (int c0 = 0; c0 < 3; ++c0)
        for (int c1 = 0; c1 < 3; ++c1)
            fprintf(out, "%.6f ", p1[c0][c1]);

    fprintf(out, "%.6f ", P2);
    for (int c0 = 0; c0 < 3; ++c0)
        for (int c1 = 0; c1 < 3; ++c1)
            fprintf(out, "%.6f ", p2[c0][c1]);

    // Sauvegarder les 9 nombres de SNPs
    for (int c0 = 0; c0 < 3; ++c0)
        for (int c1 = 0; c1 < 3; ++c1)
            fprintf(out, "%d ", nsnps[c0][c1]); 
    
    // Calculer toutes les sommes d'abord
    double sum_pihat00 = 0.0;
    double sum_pihat01 = 0.0;
    double sum_pihat10 = 0.0;
    double sum_pihat11 = 0.0;
    
    for (int c0 = 0; c0 < 3; ++c0) {
        for (int c1 = 0; c1 < 3; ++c1) {
            sum_pihat00 += pihat00[c0][c1];
            sum_pihat01 += pihat01[c0][c1];
            sum_pihat10 += pihat10[c0][c1];
            sum_pihat11 += pihat11[c0][c1];
        }
    }
    
    // Trouver la somme maximale
    double max_sum = sum_pihat00;
    int max_type = 0; // 0=00, 1=01, 2=10, 3=11
    
    if (sum_pihat01 > max_sum) { max_sum = sum_pihat01; max_type = 1; }
    if (sum_pihat10 > max_sum) { max_sum = sum_pihat10; max_type = 2; }
    if (sum_pihat11 > max_sum) { max_sum = sum_pihat11; max_type = 3; }
    
    // Sauvegarder d'abord la somme maximale et ses 9 valeurs individuelles
    fprintf(out, "%.6f ", max_sum);
    if (max_type == 0) {
        for (int c0 = 0; c0 < 3; ++c0)
            for (int c1 = 0; c1 < 3; ++c1)
                fprintf(out, "%.6f ", pihat00[c0][c1]);
    } else if (max_type == 1) {
        for (int c0 = 0; c0 < 3; ++c0)
            for (int c1 = 0; c1 < 3; ++c1)
                fprintf(out, "%.6f ", pihat01[c0][c1]);
    } else if (max_type == 2) {
        for (int c0 = 0; c0 < 3; ++c0)
            for (int c1 = 0; c1 < 3; ++c1)
                fprintf(out, "%.6f ", pihat10[c0][c1]);
    } else {
        for (int c0 = 0; c0 < 3; ++c0)
            for (int c1 = 0; c1 < 3; ++c1)
                fprintf(out, "%.6f ", pihat11[c0][c1]);
    }
    
    // Sauvegarder le pihat opposé (00<->11, 01<->10)
    int opposite_type;
    double opposite_sum;
    if (max_type == 0) {
        // pihat00 opposé = pihat11
        opposite_type = 3;
        opposite_sum = sum_pihat11;
        fprintf(out, "%.6f ", opposite_sum);
        for (int c0 = 0; c0 < 3; ++c0)
            for (int c1 = 0; c1 < 3; ++c1)
                fprintf(out, "%.6f ", pihat11[c0][c1]);
    } else if (max_type == 1) {
        // pihat01 opposé = pihat10
        opposite_type = 2;
        opposite_sum = sum_pihat10;
        fprintf(out, "%.6f ", opposite_sum);
        for (int c0 = 0; c0 < 3; ++c0)
            for (int c1 = 0; c1 < 3; ++c1)
                fprintf(out, "%.6f ", pihat10[c0][c1]);
    } else if (max_type == 2) {
        // pihat10 opposé = pihat01
        opposite_type = 1;
        opposite_sum = sum_pihat01;
        fprintf(out, "%.6f ", opposite_sum);
        for (int c0 = 0; c0 < 3; ++c0)
            for (int c1 = 0; c1 < 3; ++c1)
                fprintf(out, "%.6f ", pihat01[c0][c1]);
    } else {
        // pihat11 opposé = pihat00
        opposite_type = 0;
        opposite_sum = sum_pihat00;
        fprintf(out, "%.6f ", opposite_sum);
        for (int c0 = 0; c0 < 3; ++c0)
            for (int c1 = 0; c1 < 3; ++c1)
                fprintf(out, "%.6f ", pihat00[c0][c1]);
    }
    
    // Trouver le maximum parmi les deux pihat restants (exclure max et opposite)
    int remaining_max_type = -1;
    double remaining_max_sum = -1.0;
    
    if (max_type != 0 && opposite_type != 0) {
        if (sum_pihat00 > remaining_max_sum) {
            remaining_max_sum = sum_pihat00;
            remaining_max_type = 0;
        }
    }
    if (max_type != 1 && opposite_type != 1) {
        if (sum_pihat01 > remaining_max_sum) {
            remaining_max_sum = sum_pihat01;
            remaining_max_type = 1;
        }
    }
    if (max_type != 2 && opposite_type != 2) {
        if (sum_pihat10 > remaining_max_sum) {
            remaining_max_sum = sum_pihat10;
            remaining_max_type = 2;
        }
    }
    if (max_type != 3 && opposite_type != 3) {
        if (sum_pihat11 > remaining_max_sum) {
            remaining_max_sum = sum_pihat11; 
            remaining_max_type = 3;
        }
    }
    
    // Sauvegarder d'abord le maximum des deux pihat restants
    if (remaining_max_type == 0) {
        fprintf(out, "%.6f ", sum_pihat00);
        for (int c0 = 0; c0 < 3; ++c0)
            for (int c1 = 0; c1 < 3; ++c1)
                fprintf(out, "%.6f ", pihat00[c0][c1]);
    } else if (remaining_max_type == 1) {
        fprintf(out, "%.6f ", sum_pihat01);
        for (int c0 = 0; c0 < 3; ++c0)
            for (int c1 = 0; c1 < 3; ++c1)
                fprintf(out, "%.6f ", pihat01[c0][c1]);
    } else if (remaining_max_type == 2) {
        fprintf(out, "%.6f ", sum_pihat10);
        for (int c0 = 0; c0 < 3; ++c0)
            for (int c1 = 0; c1 < 3; ++c1)
                fprintf(out, "%.6f ", pihat10[c0][c1]);
    } else if (remaining_max_type == 3) {
        fprintf(out, "%.6f ", sum_pihat11);
        for (int c0 = 0; c0 < 3; ++c0)
            for (int c1 = 0; c1 < 3; ++c1)
                fprintf(out, "%.6f ", pihat11[c0][c1]);
    }
    
    // Sauvegarder l'autre pihat restant (exclure max, opposite et remaining_max)
    if (max_type != 0 && opposite_type != 0 && remaining_max_type != 0) {
        fprintf(out, "%.6f ", sum_pihat00);
        for (int c0 = 0; c0 < 3; ++c0)
            for (int c1 = 0; c1 < 3; ++c1)
                fprintf(out, "%.6f ", pihat00[c0][c1]);
    }
    if (max_type != 1 && opposite_type != 1 && remaining_max_type != 1) {
        fprintf(out, "%.6f ", sum_pihat01);
        for (int c0 = 0; c0 < 3; ++c0)
            for (int c1 = 0; c1 < 3; ++c1)
                fprintf(out, "%.6f ", pihat01[c0][c1]);
    }
    if (max_type != 2 && opposite_type != 2 && remaining_max_type != 2) {
        fprintf(out, "%.6f ", sum_pihat10);
        for (int c0 = 0; c0 < 3; ++c0)
            for (int c1 = 0; c1 < 3; ++c1)
                fprintf(out, "%.6f ", pihat10[c0][c1]); 
    }
    if (max_type != 3 && opposite_type != 3 && remaining_max_type != 3) {
        fprintf(out, "%.6f ", sum_pihat11);
        for (int c0 = 0; c0 < 3; ++c0)
            for (int c1 = 0; c1 < 3; ++c1)
                fprintf(out, "%.6f ", pihat11[c0][c1]);
    }
    

    fprintf(out, "%d\n", type);

    fclose(out);
    return 0;
}
