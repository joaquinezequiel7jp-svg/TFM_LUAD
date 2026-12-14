# Bibliografía de la memoria (TFM LUAD)

Creada el 11/12/2026. Formato Vancouver (NLM). La numeración definitiva se asigna por orden de aparición en el texto al redactar; acá van agrupadas por uso.

**Qué significa "Verificada":** que autores, título, revista, año, volumen, páginas y DOI salen del registro de Crossref (o de la fuente indicada), que el DOI resuelve y que no figura retractación. **No** significa que el artículo diga lo que le atribuimos: eso se comprueba en la lectura (columna "Notas" y `busqueda_bibliografica.md`).

**Año:** se usa el año del número impreso cuando difiere del de publicación en línea (STAR 2013, featureCounts 2014, Abeel 2010, Degenhardt 2019, Nygaard 2016, Kauffmann 2009, ECMarker 2021).

**Fuente de los datos:** `bib/registros_completos.json` (salida de `verify_dois` del 11/12/2026). Los nombres de autores y las abreviaturas de revistas se convirtieron con un script; revisar los acentos al pasar a Word.

## A. Datos y herramientas

| Clave | Referencia (Vancouver) | Para qué se cita | Verificada | Notas |
|---|---|---|---|---|
| Seo 2012 | Seo J, Ju YS, Lee W, Shin J, Lee JK, Bleazard T, et al. The transcriptional landscape and mutational profile of lung adenocarcinoma. Genome Res. 2012;22(11):2109–2119. doi:10.1101/gr.145144.112 | Origen de la cohorte Seo (72 pares tumor/normal, RNA-seq). | sí (Crossref) |  |
| Prodduturi 2018 | Prodduturi N, Bhagwate A, Kocher JA, Sun Z. Indel sensitive and comprehensive variant/mutation detection from RNA sequencing data for precision medicine. BMC Med Genomics. 2018;11(Suppl 3):67. doi:10.1186/s12920-018-0391-5 | Trabajo que reanaliza Seo (PanMutsRx); fuente del dataset y del preprocesamiento de referencia. | sí (Crossref) |  |
| TCGA LUAD | Cancer Genome Atlas Research Network. Comprehensive molecular profiling of lung adenocarcinoma. Nature. 2014;511(7511):543–550. doi:10.1038/nature13385 | Cohorte TCGA-LUAD: descripción molecular original. | sí (Crossref) | Tiene fe de erratas (10.1038/nature13879) y corrección de 2018 (10.1038/s41586-018-0228-6): revisarlas antes de citar cifras. |
| CPTAC LUAD | Gillette MA, Satpathy S, Cao S, Dhanasekaran SM, Vasaikar SV, Krug K, et al. Proteogenomic Characterization Reveals Therapeutic Vulnerabilities in Lung Adenocarcinoma. Cell. 2020;182(1):200–225.e35. doi:10.1016/j.cell.2020.06.013 | Cohorte CPTAC-3 LUAD: descripción original. | sí (Crossref) |  |
| GDC Heath 2021 | Heath AP, Ferretti V, Agrawal S, An M, Angelakos JC, Arya R, et al. The NCI Genomic Data Commons. Nat Genet. 2021;53(3):257–262. doi:10.1038/s41588-021-00791-5 | Genomic Data Commons como portal de los datos de TCGA y CPTAC. | sí (Crossref) | Tiene una corrección (10.1038/s41588-021-00883-2). |
| GDC Zhang 2021 | Zhang Z, Hernandez K, Savage J, Li S, Miller D, Agrawal S, et al. Uniform genomic data analysis in the NCI Genomic Data Commons. Nat Commun. 2021;12(1):1226. doi:10.1038/s41467-021-21254-9 | Pipeline armonizado del GDC (STAR, conteos por gen) que aplicamos también a Seo. | sí (Crossref) |  |
| SRA Leinonen 2011 | Leinonen R, Sugawara H, Shumway M; International Nucleotide Sequence Database Collaboration. The Sequence Read Archive. Nucleic Acids Res. 2011;39(Database issue):D19–D21. doi:10.1093/nar/gkq1019 | Archivo de lecturas del que se descargan los FASTQ de Seo. | sí (Crossref; autor colectivo corregido a mano) |  |
| GENCODE | Frankish A, Diekhans M, Jungreis I, Lagarde J, Loveland JE, Mudge JM, et al. GENCODE 2021. Nucleic Acids Res. 2021;49(D1):D916–D923. doi:10.1093/nar/gkaa1087 | Anotación génica de referencia (versión del GDC, v36). | sí (Crossref) | Decisión del 11/12: GENCODE 2021 por corresponder a la versión usada (v36). Confirmar v36 en los registros. |
| Galaxy 2024 | Galaxy Community, Abueg LAL, Afgan E, Allart O, Awan AH, Bacon WA, et al. The Galaxy platform for accessible, reproducible, and collaborative data analyses: 2024 update. Nucleic Acids Res. 2024;52(W1):W83–W94. doi:10.1093/nar/gkae410 | Plataforma en la que se procesó Seo (.org y .eu). | sí (Crossref) |  |
| STAR | Dobin A, Davis CA, Schlesinger F, Drenkow J, Zaleski C, Jha S, et al. STAR: ultrafast universal RNA-seq aligner. Bioinformatics. 2013;29(1):15–21. doi:10.1093/bioinformatics/bts635 | Alineamiento de lecturas al genoma. | sí (Crossref) |  |
| featureCounts | Liao Y, Smyth GK, Shi W. featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. Bioinformatics. 2014;30(7):923–930. doi:10.1093/bioinformatics/btt656 | Conteo de lecturas por gen. | sí (Crossref) |  |
| how_are_we_stranded_here | Signal B, Kahlke T. how_are_we_stranded_here: quick determination of RNA-Seq strandedness. BMC Bioinformatics. 2022;23(1):49. doi:10.1186/s12859-022-04572-7 | Determinación de la hebra de la biblioteca (control de calidad, regla del conjunto de análisis). | sí (Crossref) |  |
| RSeQC | Wang L, Wang S, Li W. RSeQC: quality control of RNA-seq experiments. Bioinformatics. 2012;28(16):2184–2185. doi:10.1093/bioinformatics/bts356 | Inferencia de hebra (infer_experiment) usada por how_are_we_stranded_here. | sí (Crossref) |  |
| TMM | Robinson MD, Oshlack A. A scaling normalization method for differential expression analysis of RNA-seq data. Genome Biol. 2010;11(3):R25. doi:10.1186/gb-2010-11-3-r25 | Normalización de tamaños de librería para limma-voom. | sí (Crossref) |  |
| limma | Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 2015;43(7):e47–e47. doi:10.1093/nar/gkv007 | Modelo lineal y estadístico t moderado (filtro de S, control del ranking). | sí (Crossref) |  |
| voom | Law CW, Chen Y, Shi W, Smyth GK. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. Genome Biol. 2014;15(2):R29. doi:10.1186/gb-2014-15-2-r29 | Pesos de precisión para usar limma con conteos. | sí (Crossref) |  |
| TREAT | McCarthy DJ, Smyth GK. Testing significance relative to a fold-change threshold is a TREAT. Bioinformatics. 2009;25(6):765–771. doi:10.1093/bioinformatics/btp053 | Prueba contra un umbral de log2FC (treat, lfc = 1). | sí (Crossref) |  |
| DESeq2 | Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol. 2014;15(12):550. doi:10.1186/s13059-014-0550-8 | VST, expresión diferencial pareada y estadístico de Wald para el ranking de GSEA. | sí (Crossref) | Se cita la versión de Genome Biology, no el preprint. |
| BH | Benjamini Y, Hochberg Y. Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. J R Stat Soc Series B Stat Methodol. 1995;57(1):289–300. doi:10.1111/j.2517-6161.1995.tb02031.x | Corrección de comparaciones múltiples (FDR). | sí (Crossref) |  |
| Boruta | Kursa MB, Rudnicki WR. Feature Selection with the Boruta Package. J Stat Softw. 2010;36(11). doi:10.18637/jss.v036.i11 | Método B4 de selección de genes (todos los relevantes). | sí (Crossref) |  |
| random forest | Breiman L. Random Forests. Mach Learn. 2001;45(1):5–32. doi:10.1023/a:1010933404324 | Base de Boruta y clasificador de C2. | sí (Crossref) |  |
| ranger | Wright MN, Ziegler A. ranger: A Fast Implementation of Random Forests for High Dimensional Data in C++ and R. J Stat Softw. 2017;77(1). doi:10.18637/jss.v077.i01 | Implementación de random forest usada en C2. | sí (Crossref) |  |
| elastic net | Zou H, Hastie T. Regularization and Variable Selection Via the Elastic Net. J R Stat Soc Series B Stat Methodol. 2005;67(2):301–320. doi:10.1111/j.1467-9868.2005.00503.x | Método de selección con penalización mixta. | sí (Crossref) |  |
| glmnet | Friedman J, Hastie T, Tibshirani R. Regularization Paths for Generalized Linear Models via Coordinate Descent. J Stat Softw. 2010;33(1). doi:10.18637/jss.v033.i01 | Implementación de elastic net y ridge (cv.glmnet). | sí (Crossref) |  |
| GSEA | Subramanian A, Tamayo P, Mootha VK, Mukherjee S, Ebert BL, Gillette MA, et al. Gene set enrichment analysis: A knowledge-based approach for interpreting genome-wide expression profiles. Proc Natl Acad Sci U S A. 2005;102(43):15545–15550. doi:10.1073/pnas.0506580102 | Análisis de enriquecimiento de conjuntos (script 8b). | sí (Crossref) |  |
| fgsea | Korotkevich G, Sukhov V, Budin N, Shpak B, Artyomov MN, Sergushichev A. Fast gene set enrichment analysis. bioRxiv [Preprint]. 2016. doi:10.1101/060012 | Implementación rápida de GSEA usada en R. | sí (Crossref) | Preprint sin versión en revista. |
| clusterProfiler 4 | Wu T, Hu E, Xu S, Chen M, Guo P, Dai Z, et al. clusterProfiler 4.0: A universal enrichment tool for interpreting omics data. Innovation (Camb). 2021;2(3):100141. doi:10.1016/j.xinn.2021.100141 | ORA (script 8c). | sí (Crossref) |  |
| Hallmark | Liberzon A, Birger C, Thorvaldsdóttir H, Ghandi M, Mesirov JP, Tamayo P. The Molecular Signatures Database Hallmark Gene Set Collection. Cell Syst. 2015;1(6):417–425. doi:10.1016/j.cels.2015.12.004 | Colección principal de vías (MSigDB Hallmark). | sí (Crossref) |  |
| Reactome | Gillespie M, Jassal B, Stephan R, Milacic M, Rothfels K, Senff-Ribeiro A, et al. The reactome pathway knowledgebase 2022. Nucleic Acids Res. 2022;50(D1):D687–D692. doi:10.1093/nar/gkab1028 | Colección secundaria de vías. | sí (Crossref) |  |

## B. Fundamentos del diseño

| Clave | Referencia (Vancouver) | Para qué se cita | Verificada | Notas |
|---|---|---|---|---|
| Ambroise | Ambroise C, McLachlan GJ. Selection bias in gene extraction on the basis of microarray gene-expression data. Proc Natl Acad Sci U S A. 2002;99(10):6562–6566. doi:10.1073/pnas.102102699 | Sesgo de selección: repetir la selección dentro de cada grupo de la validación cruzada (A1). | sí (Crossref) |  |
| Ein-Dor | Ein-Dor L, Kela I, Getz G, Givol D, Domany E. Outcome signature genes in breast cancer: is there a unique set? Bioinformatics. 2005;21(2):171–178. doi:10.1093/bioinformatics/bth469 | Firmas distintas pueden predecir igual: interpretación del Jaccard entre paneles. | sí (Crossref) | La 1.ª búsqueda devolvió un resumen de congreso; corregido al artículo de Bioinformatics. |
| Meinshausen | Meinshausen N, Bühlmann P. Stability Selection. J R Stat Soc Series B Stat Methodol. 2010;72(4):417–473. doi:10.1111/j.1467-9868.2010.00740.x | Selección por estabilidad bajo remuestreo: marco del nivel de estabilidad. | sí (Crossref) |  |
| Saeys | Saeys Y, Abeel T, Van de Peer Y. Robust feature selection using ensemble feature selection techniques. En: Daelemans W, Goethals B, Morik K, editores. Machine Learning and Knowledge Discovery in Databases (ECML PKDD 2008). Berlín: Springer; 2008. p. 313–325. (Lecture Notes in Computer Science; vol. 5212). doi:10.1007/978-3-540-87481-2_21 | Selección de variables por ensamble: fundamento del consenso de tres métodos. | sí (Crossref; formato de capítulo armado a mano) |  |
| Abeel | Abeel T, Helleputte T, Van de Peer Y, Dupont P, Saeys Y. Robust biomarker identification for cancer diagnosis with ensemble feature selection methods. Bioinformatics. 2010;26(3):392–398. doi:10.1093/bioinformatics/btp630 | Ensamble de selección para biomarcadores de cáncer: precedente del consenso. | sí (Crossref; apellido corregido a mano) |  |
| Nilsson | Nilsson R, Peña JM, Björkegren J, Tegnér J. Consistent feature selection for pattern recognition in polynomial time. J Mach Learn Res. 2007;8:589–612. | Distinción todos-relevantes vs mínimo-óptimo (por qué Boruta y elastic net eligen distinto). | sí (web de la revista, jmlr.org; sin DOI) |  |
| Degenhardt | Degenhardt F, Seifert S, Szymczak S. Evaluation of variable selection methods for random forests and omics data sets. Brief Bioinform. 2019;20(2):492–503. doi:10.1093/bib/bbx124 | Comparación de métodos de selección con random forest en ómicas (apoyo a Boruta). | sí (Crossref) |  |
| Liao Shi 2020 | Liao Y, Shi W. Read trimming is not required for mapping and quantification of RNA-seq reads at the gene level. NAR Genom Bioinform. 2020;2(3):lqaa068. doi:10.1093/nargab/lqaa068 | El recorte de lecturas no es necesario a nivel de gen (comparación T0/T1/T4). | sí (Crossref) |  |
| Williams 2016 | Williams CR, Baccarella A, Parrish JZ, Kim CC. Trimming of sequence reads alters RNA-Seq gene expression estimates. BMC Bioinformatics. 2016;17(1):103. doi:10.1186/s12859-016-0956-2 | El recorte agresivo altera las estimaciones de expresión. | sí (Crossref) |  |
| Alharbi 2023 | Alharbi F, Vakanski A. Machine Learning Methods for Cancer Classification Using Gene Expression Data: A Review. Bioengineering (Basel). 2023;10(2):173. doi:10.3390/bioengineering10020173 | Marco de los tipos de selección de variables (filtro, envoltorio, integrado, híbrido). | sí (Crossref) |  |

## C. Control de calidad y conjunto de análisis

| Clave | Referencia (Vancouver) | Para qué se cita | Verificada | Notas |
|---|---|---|---|---|
| Leys 2013 | Leys C, Ley C, Klein O, Bernard P, Licata L. Detecting outliers: Do not use standard deviation around the mean, use absolute deviation around the median. J Exp Soc Psychol. 2013;49(4):764–766. doi:10.1016/j.jesp.2013.03.013 | Detección de atípicos con la desviación absoluta mediana (regla de 5 MAD). | sí (Crossref) |  |
| Wright 2014 | Wright FA, Sullivan PF, Brooks AI, Zou F, Sun W, Xia K, et al. Heritability and genomics of gene expression in peripheral blood. Nat Genet. 2014;46(5):430–437. doi:10.1038/ng.2951 | Origen del estadístico D de GTEx (correlación con el perfil mediano). | sí (Crossref) |  |
| Kauffmann 2009 | Kauffmann A, Gentleman R, Huber W. arrayQualityMetrics—a bioconductor package for quality assessment of microarray data. Bioinformatics. 2009;25(3):415–416. doi:10.1093/bioinformatics/btn647 | Detección de arreglos atípicos por distancias (arrayQualityMetrics). | sí (Crossref) |  |
| Vargha Delaney | Vargha A, Delaney HD. A critique and improvement of the "CL" common language effect size statistics of McGraw and Wong. J Educ Behav Stat. 2000;25(2):101–132. doi:10.2307/1165329 | Tamaño del efecto A de Vargha-Delaney. | sí (Crossref); páginas finales (–132) no están en Crossref: comprobar |  |

## D. Comparación de métodos de expresión diferencial

| Clave | Referencia (Vancouver) | Para qué se cita | Verificada | Notas |
|---|---|---|---|---|
| Soneson | Soneson C, Delorenzi M. A comparison of methods for differential expression analysis of RNA-seq data. BMC Bioinformatics. 2013;14(1):91. doi:10.1186/1471-2105-14-91 | Comparación de métodos de expresión diferencial en RNA-seq. | sí (Crossref) |  |
| Schurch | Schurch NJ, Schofield P, Gierliński M, Cole C, Sherstnev A, Singh V, et al. How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use? RNA. 2016;22(6):839–851. doi:10.1261/rna.053959.115 | Réplicas necesarias y elección de método. | sí (Crossref) |  |
| Li 2022 | Li Y, Ge X, Peng F, Li W, Li JJ. Exaggerated false positives by popular differential expression methods when analyzing human population samples. Genome Biol. 2022;23(1):79. doi:10.1186/s13059-022-02648-4 | Falsos positivos de DESeq2/edgeR con muestras poblacionales humanas (ver corrección 2026). | sí (Crossref) | Corrección publicada en 2026 (10.1186/s13059-026-04348-9): leerla antes de usarlo en la Discusión. |
| Bernau 2014 | Bernau C, Riester M, Boulesteix AL, Parmigiani G, Huttenhower C, Waldron L, et al. Cross-study validation for the assessment of prediction algorithms. Bioinformatics. 2014;30(12):i105–i112. doi:10.1093/bioinformatics/btu279 | Validación entre estudios: la validación cruzada sobreestima el rendimiento frente a otro estudio; respalda la rotación entre cohortes y leer con cautela el AUC de A1. | sí (Crossref) | Leído completo (PMC4058929, 11/12). Ficha en `busqueda_bibliografica.md`. |
| Patil 2018 | Patil P, Parmigiani G. Training replicable predictors in multiple studies. Proc Natl Acad Sci U S A. 2018;115(11):2578–2583. doi:10.1073/pnas.1708283115 | Entrenar con varios estudios mejora la replicabilidad: apoyo a entrenar con dos cohortes. | sí (Crossref) | Solo resumen. |

## E. Efectos técnicos y de lote (Discusión)

| Clave | Referencia (Vancouver) | Para qué se cita | Verificada | Notas |
|---|---|---|---|---|
| Leek 2010 | Leek JT, Scharpf RB, Bravo HC, Simcha D, Langmead B, Johnson WE, et al. Tackling the widespread and critical impact of batch effects in high-throughput data. Nat Rev Genet. 2010;11(10):733–739. doi:10.1038/nrg2825 | Marco general de los efectos de lote. | sí (Crossref) |  |
| Nygaard | Nygaard V, Rødland EA, Hovig E. Methods that remove batch effects while retaining group differences may lead to exaggerated confidence in downstream analyses. Biostatistics. 2016;17(1):29–39. doi:10.1093/biostatistics/kxv027 | Corregir lote con grupos desbalanceados exagera la confianza: por qué no usamos ComBat. | sí (Crossref) | Leído completo (PMC4679072, 11/12). Ficha en `busqueda_bibliografica.md` §7.2. |
| Towfic 2016 | Towfic F, Kusko R, Zeskind B. Letter to the editor response: Nygaard et al. Biostatistics. 2016;kxw031. doi:10.1093/biostatistics/kxw031 | Respuesta a Nygaard: aceptan la premisa; discuten el reanálisis (réplicas técnicas) y proponen modelos mixtos. | sí (Crossref; volumen y páginas no figuran en Crossref: comprobar) | Leído completo (PMC5379915, 11/12). |
| Lauss 2013 | Lauss M, Visne I, Kriegner A, Ringnér M, Jönsson G, Höglund M. Monitoring of technical variation in quantitative high-throughput datasets. Cancer Inform. 2013;12:193–201. doi:10.4137/CIN.S12862 | Ejes de la PCA contra anotaciones técnicas en TCGA (precedente de nuestras vías 2 y 3). | sí (Crossref; páginas de PMC, 16/11) |  |
| Dvinge 2014 | Dvinge H, Ries RE, Ilagan JO, Stirewalt DL, Meshinchi S, Bradley RK. Sample processing obscures cancer-specific alterations in leukemic transcriptomes. Proc Natl Acad Sci U S A. 2014;111(47):16802–16807. doi:10.1073/pnas.1413374111 | Artefactos de procesamiento que se hacen pasar por diferencias tumor/normal. | sí (Crossref) |  |
| Gallego Romero 2014 | Gallego Romero I, Pai AA, Tung J, Gilad Y. RNA-seq: impact of RNA degradation on transcript quantification. BMC Biol. 2014;12(1):42. doi:10.1186/1741-7007-12-42 | La degradación del ARN afecta a los genes de forma no uniforme. | sí (Crossref) |  |
| Ferreira 2018 | Ferreira PG, Muñoz-Aguirre M, Reverter F, Godinho CPS, Sousa A, Amadoz A, et al. The effects of death and post-mortem cold ischemia on human tissue transcriptomes. Nat Commun. 2018;9(1):490. doi:10.1038/s41467-017-02772-x | Efecto del tiempo de isquemia sobre el transcriptoma. | sí (Crossref) |  |
| Caboux 2013 | Caboux E, Paciencia M, Durand G, Robinot N, Wozniak MB, Galateau-Salle F, et al. Impact of Delay to Cryopreservation on RNA Integrity and Genome-Wide Expression Profiles in Resected Tumor Samples. PLoS One. 2013;8(11):e79826. doi:10.1371/journal.pone.0079826 | Demora a la criopreservación en muestras quirúrgicas (pulmón poco sensible). | sí (Crossref) |  |

## F. Introducción y trabajos relacionados

| Clave | Referencia (Vancouver) | Para qué se cita | Verificada | Notas |
|---|---|---|---|---|
| GLOBOCAN 2022 | Bray F, Laversanne M, Sung H, Ferlay J, Siegel RL, Soerjomataram I, et al. Global cancer statistics 2022: GLOBOCAN estimates of incidence and mortality worldwide for 36 cancers in 185 countries. CA Cancer J Clin. 2024;74(3):229–263. doi:10.3322/caac.21834 | Epidemiología mundial del cáncer de pulmón. | sí (Crossref) |  |
| Siegel 2026 | Siegel RL, Kratzer TB, Wagle NS, Sung H, Jemal A. Cancer statistics, 2026. CA Cancer J Clin. 2026;76(1):e70043. doi:10.3322/caac.70043 | Epidemiología en EE. UU. (dato más reciente). | sí (Crossref) |  |
| KnowSeq | Castillo-Secilla D, Gálvez JM, Carrillo-Perez F, Verona-Almeida M, Redondo-Sánchez D, Ortuno FM, et al. KnowSeq R-Bioc package: The automatic smart gene expression tool for retrieving relevant biological knowledge. Comput Biol Med. 2021;133:104387. doi:10.1016/j.compbiomed.2021.104387 | Esquema genes diferenciales → selección → clasificadores → enriquecimiento. | sí (Crossref) |  |
| ECMarker | Jin T, Nguyen ND, Talos F, Wang D. ECMarker: interpretable machine learning model identifies gene expression biomarkers predicting clinical outcomes and reveals molecular mechanisms of human disease in early stages. Bioinformatics. 2021;37(8):1115–1124. doi:10.1093/bioinformatics/btaa935 | Validación funcional y clínica de biomarcadores en TCGA. | sí (Crossref) |  |
| Lyu Haque 2018 | Lyu B, Haque A. Deep Learning Based Tumor Type Classification Using Gene Expression Data. En: Proceedings of the 2018 ACM International Conference on Bioinformatics, Computational Biology, and Health Informatics (BCB '18). Nueva York: ACM; 2018. p. 89–96. doi:10.1145/3233547.3233588 | Contraste: biomarcadores que reflejan el tejido de origen (pan-cáncer). | sí (Crossref) |  |
| Abdelwahab 2022 | Abdelwahab O, Awad N, Elserafy M, Badr E. A feature selection-based framework to identify biomarkers for cancer diagnosis: a focus on lung adenocarcinoma. PLoS One. 2022;17(9):e0269126. doi:10.1371/journal.pone.0269126 | Precedente directo: consenso de tres métodos de selección (MI-SVM, RFE-SVM, random forest) en TCGA-LUAD tumor/normal con validación externa (GSE81089). | sí (Crossref) | Leído completo (PMC9447897, 11/12). Lectura crítica en `busqueda_bibliografica.md` §6. |
| Wu 2026 | Wu X, Wu X, Chen Q. A multi-algorithm machine learning framework identifies FGD5, LRRC36, C8B, and MYOC as novel diagnostic biomarkers in lung adenocarcinoma. Discov Oncol. 2026;17(1):354. doi:10.1007/s12672-026-04505-3 | Ejemplo de panel diagnóstico de LUAD con cohortes de GEO y TCGA juntadas. | sí (Crossref) | Solo resumen. |
| Wu 2025 | Wu S, Pan J, Zheng Y, Pan Q, Tan Y. Integration of machine learning, bioinformatics, and experimental validation to identify novel diagnostic and prognostic biomarkers associated with succinylation in lung adenocarcinoma. Drug Dev Res. 2025;86(7):e70184. doi:10.1002/ddr.70184 | Ejemplo de panel diagnóstico entrenado en GEO y validado en TCGA. | sí (Crossref) | Solo resumen. |

## F2. Validación funcional: solapamiento, vías y paneles (13/12)

| Clave | Referencia (Vancouver) | Para qué se cita | Verificada | Notas |
|---|---|---|---|---|
| Merico 2010 | Merico D, Isserlin R, Stueker O, Emili A, Bader GD. Enrichment Map: a network-based method for gene-set enrichment visualization and interpretation. PLoS One. 2010;5(11):e13984. doi:10.1371/journal.pone.0013984 | Mapa de enriquecimiento y coeficiente de solapamiento entre rutas (bloque 3). | sí (Crossref) | Sin leer completo (13/12): comprobar lo que se le atribuye antes de citar. |
| Reimand 2019 | Reimand J, Isserlin R, Voisin V, Kucera M, Tannus-Lopes C, Rostamianfar A, et al. Pathway enrichment analysis and visualization of omics data using g:Profiler, GSEA, Cytoscape and EnrichmentMap. Nat Protoc. 2019;14(2):482–517. doi:10.1038/s41596-018-0103-9 | Protocolo de referencia: GSEA, leading edge y mapa de enriquecimiento. | sí (Crossref) | Sin leer completo (13/12): comprobar lo que se le atribuye antes de citar. |
| Khatri 2012 | Khatri P, Sirota M, Butte AJ. Ten years of pathway analysis: current approaches and outstanding challenges. PLoS Comput Biol. 2012;8(2):e1002375. doi:10.1371/journal.pcbi.1002375 | Supuestos y limitaciones del ORA (bloque 4). | sí (Crossref) | Sin leer completo (13/12): comprobar lo que se le atribuye antes de citar. |
| Goeman 2007 | Goeman JJ, Bühlmann P. Analyzing gene expression data in terms of gene sets: methodological issues. Bioinformatics. 2007;23(8):980–987. doi:10.1093/bioinformatics/btm051 | Pruebas de conjuntos de genes y su referencia de azar (por qué no el hipergeométrico simple). | sí (Crossref) | Sin leer completo (13/12): comprobar lo que se le atribuye antes de citar. |
| Venet 2011 | Venet D, Dumont JE, Detours V. Most random gene expression signatures are significantly associated with breast cancer outcome. PLoS Comput Biol. 2011;7(10):e1002240. doi:10.1371/journal.pcbi.1002240 | Comparar contra firmas al azar comparables (bloque 4). | sí (Crossref) | Sin leer completo (13/12): comprobar lo que se le atribuye antes de citar. |
| Fan 2006 | Fan C, Oh DS, Wessels L, Weigelt B, Nuyten DSA, Nobel AB, et al. Concordance among gene-expression-based predictors for breast cancer. N Engl J Med. 2006;355(6):560–569. doi:10.1056/NEJMoa052933 | Firmas distintas, predicciones concordantes (bloque 5). | sí (Crossref) | Sin leer completo (13/12): comprobar lo que se le atribuye antes de citar. |
| Reyal 2008 | Reyal F, van Vliet MH, Armstrong NJ, Horlings HM, de Visser KE, Kok M, et al. A comprehensive analysis of prognostic signatures reveals the high predictive capacity of the proliferation, immune response and RNA splicing modules in breast cancer. Breast Cancer Res. 2008;10(6):R93. doi:10.1186/bcr2192 | Firmas que comparten módulos biológicos sin compartir genes (bloque 5). | sí (Crossref) | Sin leer completo (13/12): comprobar lo que se le atribuye antes de citar. |

## G. Guías de reporte

| Clave | Referencia (Vancouver) | Para qué se cita | Verificada | Notas |
|---|---|---|---|---|
| TRIPOD+AI | Collins GS, Moons KGM, Dhiman P, Riley RD, Beam AL, Van Calster B, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. BMJ. 2024;385:e078378. doi:10.1136/bmj-2023-078378 | Lista de chequeo del modelo de predicción. | sí (Crossref) | Tiene corrección (10.1136/bmj.q902); la 1.ª búsqueda devolvió esa nota en vez del artículo. |
| STARD 2015 | Bossuyt PM, Reitsma JB, Bruns DE, Gatsonis CA, Glasziou PP, Irwig L, et al. STARD 2015: an updated list of essential items for reporting diagnostic accuracy studies. BMJ. 2015;351:h5527. doi:10.1136/bmj.h5527 | Lista de chequeo de la capacidad diagnóstica del panel. | sí (Crossref); volumen 351 no está en Crossref: comprobar |  |
| REMARK | McShane LM, Altman DG, Sauerbrei W, Taube SE, Gion M, Clark GM. Reporting Recommendations for Tumor Marker Prognostic Studies (REMARK). J Natl Cancer Inst. 2005;97(16):1180–1184. doi:10.1093/jnci/dji237 | Recomendaciones para estudios de marcadores tumorales (muestras, validación). | sí (Crossref) |  |

## H. Sin DOI (no verificadas en esta sesión)

| Clave | Referencia (Vancouver) | Para qué se cita | Verificada | Notas |
|---|---|---|---|---|
| FastQC | Andrews S. FastQC: a quality control tool for high throughput sequence data [Internet]. Cambridge: Babraham Bioinformatics; 2010 [citado AAAA MM DD]. Disponible en: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/ | Control de calidad de las lecturas. | no | Completar fecha de consulta y versión usada. |
| SRA Toolkit | SRA Toolkit Development Team. SRA Toolkit [Internet]. Bethesda: NCBI [citado AAAA MM DD]. Disponible en: https://github.com/ncbi/sra-tools | Descarga y conversión de las corridas. | no | Completar versión usada (en Galaxy). |
| Iglewicz y Hoaglin | Iglewicz B, Hoaglin DC. How to detect and handle outliers. Milwaukee: ASQC Quality Press; 1993. (ASQC Basic References in Quality Control: Statistical Techniques; vol. 16). | Puntaje z modificado con la MAD. | no | Libro: comprobar editorial y serie en un catálogo de biblioteca. |
| GTEx métodos | GTEx Consortium. Portal analysis methods, release v6p [Internet]. 2016 [citado AAAA MM DD]. Disponible en: https://storage.googleapis.com/gtex-public-data/Portal_Analysis_Methods_v6p_08182016.pdf | Correlación con el perfil mediano y filtro de genes. | sí (documento leído el 16/11) | |

## Pendiente

- **Bibliografía por gen del panel y por vía coincidente para la Discusión** (bloque 6 del diseño del 13/12).
- Leer al menos el método de Merico 2010 (corte del coeficiente de solapamiento) y de Reimand 2019.

- Búsqueda de paneles diagnósticos de LUAD con validación externa (Introducción, grupo F): primera pasada hecha el 11/12 en PubMed (5 consultas; 3 agregadas); falta Google Scholar y validación entre estudios (§2.2 de la búsqueda).
- Lectura completa: Ambroise 2002, Ein-Dor 2005 y una comparación de métodos (Soneson o Schurch). (Nygaard 2016, Towfic 2016 y Bernau 2014: leídos el 11/12.)
- Leer las correcciones de Li 2022 y TCGA 2014.
- Confirmar en los registros que la anotación usada es GENCODE v36.
