# F3 batch C - GSE132129 (low-dose quercetin, aged C57BL/6J male mice)
# Label per user gate: quercetin (single agent, senolytic proxy, downgraded evidence).
# Verified on GEO 2026-12-12: 18 samples = 3 tissues x (OM-PEG x3 vs OM-QUE x3);
# NO young control arm in this series. Only skeletal muscle has axis applicability
# (muscle ref spans: aging 2340.2 / mat 6858.6 / func 2197.4); WAT/BAT excluded.
import os, json, time, re, sys, tarfile
import numpy as np
import pandas as pd
import requests

GENSET_CSVS = {
    'maturation_high': 'gene,role\nNeat1,maturation_high\nMylk4,maturation_high\nPhkg1,maturation_high\nFilip1l,maturation_high\nThrb,maturation_high\nAgbl1,maturation_high\nHs3st5,maturation_high\nCmya5,maturation_high\nLncpint,maturation_high\nTrdn,maturation_high\nNctc1,maturation_high\nMlip,maturation_high\nSlc8a3,maturation_high\nPfkfb3,maturation_high\nZbtb16,maturation_high\nPpp1r3a,maturation_high\nObscn,maturation_high\nCamk1d,maturation_high\nTacc2,maturation_high\nPde4dip,maturation_high\nPygm,maturation_high\nLrmda,maturation_high\nPgm1,maturation_high\nAnk3,maturation_high\nPhka1,maturation_high\nPvalb,maturation_high\nTpm1,maturation_high\nKbtbd12,maturation_high\nTtn,maturation_high\nEsr1,maturation_high\nLpin1,maturation_high\n2210408F21Rik,maturation_high\nMbnl1,maturation_high\nTmem233,maturation_high\nAsb14,maturation_high\nMyot,maturation_high\nAcyp2,maturation_high\nAff1,maturation_high\nRbfox1,maturation_high\nEsrrg,maturation_high\nPrkn,maturation_high\nAtp1a2,maturation_high\nMylk2,maturation_high\nPrkaa2,maturation_high\nGpd2,maturation_high\nSlc16a10,maturation_high\nRnf150,maturation_high\nSox6,maturation_high\nMyhas,maturation_high\nAmpd1,maturation_high\nA330023F24Rik,maturation_high\nNr1d2,maturation_high\nClcn1,maturation_high\nZbtb20,maturation_high\nJph1,maturation_high\nClip1,maturation_high\nCpeb3,maturation_high\nMtus1,maturation_high\nMaf,maturation_high\nDpf3,maturation_high\nRora,maturation_high\nNeb,maturation_high\nFbxo32,maturation_high\nPde4d,maturation_high\nPrkag3,maturation_high\nTmtc1,maturation_high\nAsb5,maturation_high\nMypn,maturation_high\nRcan2,maturation_high\nCped1,maturation_high\nSnta1,maturation_high\nC2cd2,maturation_high\nKy,maturation_high\nCdh13,maturation_high\nAno5,maturation_high\nArhgap6,maturation_high\nGbe1,maturation_high\nPfkm,maturation_high\nBcl6,maturation_high\nJph2,maturation_high\nStim1,maturation_high\nAcacb,maturation_high\nNr4a1,maturation_high\nPcgf5,maturation_high\nPlcl2,maturation_high\nGpcpd1,maturation_high\nTaco1,maturation_high\nSlc25a12,maturation_high\nHk2,maturation_high\nPhtf2,maturation_high\nOsbpl6,maturation_high\nAsb2,maturation_high\nUsp2,maturation_high\nCpeb1,maturation_high\nKif16b,maturation_high\nCdk8,maturation_high\nKlhl33,maturation_high\nEepd1,maturation_high\nTsc22d3,maturation_high\nMsrb3,maturation_high\nTrim63,maturation_high\nAnk,maturation_high\nCrim1,maturation_high\nUbe2d1,maturation_high\nPpp1r12b,maturation_high\nSpeg,maturation_high\nTob2,maturation_high\nAtp8a1,maturation_high\nAtxn1,maturation_high\nCpeb4,maturation_high\nFam214a,maturation_high\nCuedc1,maturation_high\nAr,maturation_high\nIkzf2,maturation_high\nHexb,maturation_high\nMlxipl,maturation_high\nAtl2,maturation_high\nVegfa,maturation_high\nPfkfb1,maturation_high\nOsbpl9,maturation_high\nImmp2l,maturation_high\nAdcy9,maturation_high\nAcsl1,maturation_high\nPpargc1a,maturation_high\nMalat1,maturation_high\nFbxo40,maturation_high\n9530026P05Rik,maturation_high\nLrrc20,maturation_high\nMlf1,maturation_high\nPrkca,maturation_high\nKcnq5,maturation_high\nMitf,maturation_high\nPla2g4e,maturation_high\nDmd,maturation_high\nTmem38a,maturation_high\nPrkcq,maturation_high\nSmox,maturation_high\nPlcd4,maturation_high\nAmd1,maturation_high\nTbc1d1,maturation_high\nSptb,maturation_high\nUbe2g1,maturation_high\nEif4g3,maturation_high\nGhr,maturation_high\nArt1,maturation_high\nRsrp1,maturation_high\nDtna,maturation_high\nAgl,maturation_high\nLarp1b,maturation_high\nTnrc6b,maturation_high\nNr3c2,maturation_high\nMe3,maturation_high\nGpt2,maturation_high\n9330159F19Rik,maturation_high\nPdlim5,maturation_high\nAldh1a1,maturation_high\nAox1,maturation_high\nSt3gal6,maturation_high\nKlf9,maturation_high\nSlco5a1,maturation_high\n2310016D03Rik,maturation_high\nRcsd1,maturation_high\nFgf13,maturation_high\nScn4a,maturation_high\nArt3,maturation_high\nPsd3,maturation_high\nAsb18,maturation_high\nCar3,maturation_high\nMap2k6,maturation_high\nMyo5c,maturation_high\nXpr1,maturation_high\nDst,maturation_high\nNos1,maturation_high\nEll2,maturation_high\nLars2,maturation_high\nClic5,maturation_high\nClec2d,maturation_high\nKcnma1,maturation_high\nGphn,maturation_high\nGpam,maturation_high\nSar1b,maturation_high\nDcaf6,maturation_high\nCcdc50,maturation_high\nStat5b,maturation_high\nCdc14a,maturation_high\nD430041D05Rik,maturation_high\nMyom2,maturation_high\nPstpip2,maturation_high\nJak1,maturation_high\nTom1l2,maturation_high\nJarid2,maturation_high\nAbcb4,maturation_high\nWwox,maturation_high\nTef,maturation_high\nFnip1,maturation_high\nUbe2b,maturation_high\nLrrfip1,maturation_high\nVldlr,maturation_high\nPde7b,maturation_high\nNt5dc3,maturation_high\nRilpl1,maturation_high\nTob1,maturation_high\nTtll7,maturation_high\nCdkal1,maturation_high\nMacrod1,maturation_high\nDym,maturation_high\nSh3rf2,maturation_high\nEgf,maturation_high\nEno3,maturation_high\nRetreg1,maturation_high\nKlhl31,maturation_high\nRbm20,maturation_high\nTcea3,maturation_high\nPpp1r14c,maturation_high\nUsp13,maturation_high\nMyo18b,maturation_high\nSlc4a4,maturation_high\nSobp,maturation_high\nB3galnt2,maturation_high\nDock4,maturation_high\nMn1,maturation_high\nApex2,maturation_high\nOptn,maturation_high\nPpargc1b,maturation_high\nPpara,maturation_high\nCapn3,maturation_high\nFoxn3,maturation_high\nAbcc9,maturation_high\nGse1,maturation_high\nGlul,maturation_high\nOgdh,maturation_high\nMacrod2,maturation_high\nPnpla7,maturation_high\nWnk2,maturation_high\nCystm1,maturation_high\nDusp10,maturation_high\nCep85,maturation_high\nTfeb,maturation_high\nAlpk3,maturation_high\nMrps28,maturation_high\nCadm1,maturation_high\nPacsin3,maturation_high\nMapt,maturation_high\nVwa8,maturation_high\nCalm2,maturation_high\nPcca,maturation_high\nCarnmt1,maturation_high\nPptc7,maturation_high\nFilip1,maturation_high\nSh3bgr,maturation_high\nStard7,maturation_high\nMpc1,maturation_high\nAco2,maturation_high\nRasgrp3,maturation_high\nAsb15,maturation_high\nCasz1,maturation_high\nUcp3,maturation_high\nNdrg2,maturation_high\nRbm24,maturation_high\nBcas3,maturation_high\nAlpk2,maturation_high\nLrrc2,maturation_high\nWwp1,maturation_high\nVamp5,maturation_high\nNexn,maturation_high\nPcx,maturation_high\nCamk2g,maturation_high\nMet,maturation_high\nNampt,maturation_high\nClybl,maturation_high\nSlc6a6,maturation_high\nSec14l5,maturation_high\nGpi1,maturation_high\nLin52,maturation_high\nCdk19,maturation_high\nTrim54,maturation_high\nSlc41a3,maturation_high\nFggy,maturation_high\nUgp2,maturation_high\nCyp27a1,maturation_high\nGys1,maturation_high\nCamk2a,maturation_high\nAtcayos,maturation_high\nAnkrd33b,maturation_high\nTxnip,maturation_high\nPde4b,maturation_high\nCcdc91,maturation_high\nAbcc4,maturation_high\nCpe,maturation_high\nTxlnb,maturation_high\nTbc1d4,maturation_high\nTmem182,maturation_high\nCmss1,maturation_high\nPtpn3,maturation_high\nCep85l,maturation_high\nDdi2,maturation_high\nSton2,maturation_high\nPhkb,maturation_high\nEpb41,maturation_high\nSynm,maturation_high\n',
    'maturation_low': 'gene,role\nRian,maturation_low\nDlg2,maturation_low\nMeg3,maturation_low\nGrip1,maturation_low\nAdgrl3,maturation_low\nErbb4,maturation_low\nB830012L14Rik,maturation_low\nDclk1,maturation_low\nTmtc2,maturation_low\nNav3,maturation_low\nGpc6,maturation_low\nGpc3,maturation_low\nPrr16,maturation_low\nPtprd,maturation_low\nChrm3,maturation_low\nGrb10,maturation_low\nNpas3,maturation_low\nFbn2,maturation_low\nNrk,maturation_low\nKcnd2,maturation_low\nPcdh9,maturation_low\nDlk1,maturation_low\nCol25a1,maturation_low\nC430049B03Rik,maturation_low\nEnox1,maturation_low\nCdh11,maturation_low\nAY036118,maturation_low\nRobo1,maturation_low\nEpha3,maturation_low\nNrg1,maturation_low\nMirg,maturation_low\nNcam1,maturation_low\nSema6a,maturation_low\nClstn2,maturation_low\nMyh3,maturation_low\nEnah,maturation_low\nFbxl7,maturation_low\nNectin3,maturation_low\nRobo2,maturation_low\nClcn5,maturation_low\nVcan,maturation_low\nNbea,maturation_low\nNaaladl2,maturation_low\nShroom3,maturation_low\nMmp16,maturation_low\nSdk1,maturation_low\nP3h2,maturation_low\nArhgap28,maturation_low\nGnas,maturation_low\nTmem108,maturation_low\nAblim3,maturation_low\nPlce1,maturation_low\nAdgrl2,maturation_low\nPlagl1,maturation_low\nPdgfc,maturation_low\nNkain2,maturation_low\nAff3,maturation_low\nFgf14,maturation_low\nEfna5,maturation_low\nSlit2,maturation_low\nArpp21,maturation_low\nRbms3,maturation_low\nPtprt,maturation_low\nPostn,maturation_low\nAstn2,maturation_low\nPrkd1,maturation_low\nAdgrg6,maturation_low\nXist,maturation_low\nNlgn1,maturation_low\nPhldb2,maturation_low\nPtn,maturation_low\nLtbp1,maturation_low\nMagi1,maturation_low\nPiezo2,maturation_low\nCcdc141,maturation_low\nNckap5,maturation_low\nSlc24a3,maturation_low\nJam3,maturation_low\nChsy3,maturation_low\nGli3,maturation_low\nStard13,maturation_low\nAuts2,maturation_low\nCdk14,maturation_low\nMacf1,maturation_low\nLsamp,maturation_low\nEpha7,maturation_low\nCol5a2,maturation_low\nKlhl13,maturation_low\nJazf1,maturation_low\nCol3a1,maturation_low\nInpp4b,maturation_low\nPbx3,maturation_low\nPcdh11x,maturation_low\nNhs,maturation_low\nDnm3os,maturation_low\nCol12a1,maturation_low\nPpp1r9a,maturation_low\nAff2,maturation_low\nRasal2,maturation_low\nHmga2,maturation_low\nCol19a1,maturation_low\nCol11a1,maturation_low\nAlcam,maturation_low\nNcam2,maturation_low\nFrmd4a,maturation_low\nDcc,maturation_low\nSgcz,maturation_low\nHs6st2,maturation_low\nCcdc88a,maturation_low\nCdon,maturation_low\nA230057D06Rik,maturation_low\nSnap91,maturation_low\nTmem164,maturation_low\nMeis2,maturation_low\nIl1rapl2,maturation_low\nSema3a,maturation_low\nGrid2,maturation_low\nGrid1,maturation_low\nIgf2bp3,maturation_low\nFat3,maturation_low\nDcx,maturation_low\nTmeff2,maturation_low\nLdb2,maturation_low\nTanc1,maturation_low\nAdgrb3,maturation_low\nHpse2,maturation_low\nDach1,maturation_low\nPcdh7,maturation_low\nLhfp,maturation_low\nPrkg1,maturation_low\nUnc5c,maturation_low\nDzip3,maturation_low\nDkk2,maturation_low\nAkt3,maturation_low\nEpb41l3,maturation_low\nTanc2,maturation_low\nPrickle1,maturation_low\nTshz2,maturation_low\nNell1,maturation_low\nRor1,maturation_low\nCol1a2,maturation_low\nHmcn1,maturation_low\nCdh2,maturation_low\nFyn,maturation_low\nTox,maturation_low\nIl1rapl1,maturation_low\nGulp1,maturation_low\nZfp704,maturation_low\nUsp29,maturation_low\nLdlrad3,maturation_low\nFras1,maturation_low\nChn1,maturation_low\nLrch1,maturation_low\nPakap,maturation_low\nAdamts6,maturation_low\nTtc3,maturation_low\nSema5a,maturation_low\nLima1,maturation_low\nSrgap1,maturation_low\nGrm7,maturation_low\nAnkrd44,maturation_low\nMest,maturation_low\nSpats2l,maturation_low\nIgf2bp2,maturation_low\nZfpm2,maturation_low\nRyr3,maturation_low\nDync1i1,maturation_low\nCreb5,maturation_low\nNtm,maturation_low\nPkp4,maturation_low\nRalgps2,maturation_low\nSt6galnac3,maturation_low\nArhgap24,maturation_low\nSntb1,maturation_low\nNpnt,maturation_low\nDock11,maturation_low\nKif26b,maturation_low\nMir99ahg,maturation_low\nZdbf2,maturation_low\nAdam12,maturation_low\nXkr4,maturation_low\nMyh8,maturation_low\nIgf2r,maturation_low\nBnc2,maturation_low\nSncaip,maturation_low\nKirrel3,maturation_low\nMdga2,maturation_low\nKatnbl1,maturation_low\nGalntl6,maturation_low\nDiaph3,maturation_low\nMid1,maturation_low\nGnasas1,maturation_low\nGrik2,maturation_low\nFarp1,maturation_low\nFat1,maturation_low\nDock1,maturation_low\nEbf3,maturation_low\nDok5,maturation_low\nMyef2,maturation_low\nLrrc4c,maturation_low\nRunx1t1,maturation_low\nCacna1c,maturation_low\nBicd1,maturation_low\nLpar1,maturation_low\nFnbp1l,maturation_low\nCnn3,maturation_low\nSpred1,maturation_low\nPrickle2,maturation_low\nRtn4,maturation_low\nEbf2,maturation_low\nMap4k4,maturation_low\nTecrl,maturation_low\nSrgap2,maturation_low\nAdarb2,maturation_low\nKif2a,maturation_low\nEef1a1,maturation_low\nCttnbp2,maturation_low\nMed12l,maturation_low\nEvl,maturation_low\nSlc35f1,maturation_low\nGas2,maturation_low\nUtrn,maturation_low\nTspan9,maturation_low\nItm2a,maturation_low\nTsix,maturation_low\nNrxn1,maturation_low\nPtprk,maturation_low\nPlekhh2,maturation_low\nSptbn1,maturation_low\nMboat2,maturation_low\nKlhdc10,maturation_low\nOpcml,maturation_low\nLhfpl2,maturation_low\n2610307P16Rik,maturation_low\nSlc4a7,maturation_low\nCol26a1,maturation_low\nTnni1,maturation_low\nMagi2,maturation_low\nAntxr2,maturation_low\nDchs2,maturation_low\nKcnip4,maturation_low\nN4bp2,maturation_low\nTrerf1,maturation_low\nMecom,maturation_low\nFrem2,maturation_low\nBach2,maturation_low\nEbf1,maturation_low\nFn1,maturation_low\nCcser1,maturation_low\nFlrt2,maturation_low\nCelf2,maturation_low\nErc2,maturation_low\nLama2,maturation_low\nTenm4,maturation_low\nTafa2,maturation_low\nRtl1,maturation_low\nPlxna2,maturation_low\nRb1,maturation_low\nCnot6l,maturation_low\nZswim6,maturation_low\nLrrn1,maturation_low\nEml4,maturation_low\nMagi3,maturation_low\nMyo1b,maturation_low\nAirn,maturation_low\n5730522E02Rik,maturation_low\nCask,maturation_low\nThsd4,maturation_low\nMcc,maturation_low\nCapn6,maturation_low\nAtp2a2,maturation_low\nSulf1,maturation_low\nKcnt2,maturation_low\nZfp618,maturation_low\nTmem200a,maturation_low\nActc1,maturation_low\nGria3,maturation_low\nTut4,maturation_low\nNsd2,maturation_low\nLama4,maturation_low\nIgf2,maturation_low\nSorcs2,maturation_low\nSmarcc1,maturation_low\nEpha4,maturation_low\nPip4k2a,maturation_low\nCdh8,maturation_low\nPrdm5,maturation_low\nKcnb2,maturation_low\nAntxr1,maturation_low\nSrgap3,maturation_low\nNrxn3,maturation_low\nGalnt18,maturation_low\nCep170,maturation_low\nRrbp1,maturation_low\nIgf1,maturation_low\nCep112,maturation_low\nCasq2,maturation_low\nAtp13a3,maturation_low\nSec24d,maturation_low\nCdk17,maturation_low\n',
    'aging_high': 'gene,role\nRasd2,aging_high\nCiart,aging_high\nNqo1,aging_high\nAmy1,aging_high\nIghg2c,aging_high\nMaob,aging_high\nAldh1a1,aging_high\nPlekhb1,aging_high\nHivep3,aging_high\nPrkcz,aging_high\nShc2,aging_high\nTmem37,aging_high\nCdk18,aging_high\nDkk3,aging_high\nOstn,aging_high\nKatnal2,aging_high\nMap7,aging_high\nTmem132b,aging_high\nMss51,aging_high\nAsb15,aging_high\nRhpn2,aging_high\nMib1,aging_high\nHsd17b7,aging_high\nActr3b,aging_high\nWnt5b,aging_high\nGca,aging_high\nCrim1,aging_high\nCtxn3,aging_high\nCdkl2,aging_high\n2010300C02Rik,aging_high\nZfp956,aging_high\n__alignment_not_unique,aging_high\nEpb41l4b,aging_high\nSlc2a3,aging_high\nGzmm,aging_high\n4930512H18Rik,aging_high\nPld5,aging_high\nDcxr,aging_high\nSh3rf2,aging_high\nSlc15a5,aging_high\nCry2,aging_high\nAtp13a5,aging_high\nGpx3,aging_high\nSamd10,aging_high\nDbp,aging_high\nGstm2,aging_high\nArhgap44,aging_high\nD430041D05Rik,aging_high\nHook2,aging_high\nStab2,aging_high\nBnc2,aging_high\nSpint2,aging_high\nAtp9a,aging_high\nFggy,aging_high\nSlc25a28,aging_high\nAnxa7,aging_high\nVwa3b,aging_high\nKcnab1,aging_high\nSorbs2,aging_high\nMgst1,aging_high\nDpyd,aging_high\nPde7a,aging_high\nInmt,aging_high\nSlf1,aging_high\nAnkrd12,aging_high\nTrp63,aging_high\nZfp52,aging_high\nTaf9b,aging_high\nCds1,aging_high\nGalnt17,aging_high\nRbm3,aging_high\nTdrkh,aging_high\nRab20,aging_high\nIl15,aging_high\nItpr1,aging_high\nGcnt2,aging_high\nTmco4,aging_high\n2310030G06Rik,aging_high\nSpata7,aging_high\nCes1d,aging_high\nSelenbp1,aging_high\nHdac9,aging_high\nZc3h6,aging_high\nFoxp2,aging_high\nCdc14b,aging_high\nMpzl3,aging_high\nPkp2,aging_high\nBhlhe40,aging_high\nTada2a,aging_high\nCnksr1,aging_high\nMyl4,aging_high\nPrkcq,aging_high\nFam19a5,aging_high\nCacng1,aging_high\nStar,aging_high\nFbxl4,aging_high\nStk35,aging_high\nCamk2b,aging_high\nSerpini1,aging_high\nEpb41l5,aging_high\nGlul,aging_high\nMfsd13a,aging_high\nGolga7b,aging_high\nCyr61,aging_high\nNek6,aging_high\nBicd1,aging_high\nZranb1,aging_high\nIgkc,aging_high\nArhgap32,aging_high\nH2-Q7,aging_high\nGtf2ird1,aging_high\nZdhhc18,aging_high\nNbea,aging_high\nAC160336.1,aging_high\nArt5,aging_high\nA830082N09Rik,aging_high\nAcsl6,aging_high\nNfkbib,aging_high\nEpm2a,aging_high\nRapgef4,aging_high\nPeli3,aging_high\nPla2g7,aging_high\nCadm1,aging_high\nHook1,aging_high\nPer3,aging_high\nTdrp,aging_high\nTmem159,aging_high\n4930556M19Rik,aging_high\nLars2,aging_high\nOciad2,aging_high\nSfi1,aging_high\nCcdc136,aging_high\nDph7,aging_high\nPer2,aging_high\nSyt9,aging_high\n__no_feature,aging_high\nCar3,aging_high\nZfp994,aging_high\nAbcb1b,aging_high\nIdh2,aging_high\nTesk1,aging_high\nSpns2,aging_high\nApod,aging_high\nMrgprh,aging_high\nGabarapl1,aging_high\nMorn4,aging_high\nZfp318,aging_high\nCtnnbl1,aging_high\nFez1,aging_high\nCirbp,aging_high\nIrx3,aging_high\nSlc2a1,aging_high\nH2-Q6,aging_high\nPpip5k1,aging_high\nCfap36,aging_high\nSrxn1,aging_high\nCdkn2c,aging_high\nArmh4,aging_high\nLpin2,aging_high\nRtn1,aging_high\nPdp1,aging_high\nOdf3l2,aging_high\nMblac2,aging_high\nCsrnp1,aging_high\nRai14,aging_high\nItgb5,aging_high\nLrp1b,aging_high\nChchd6,aging_high\nPik3cb,aging_high\n4931406C07Rik,aging_high\nIfit3b,aging_high\nAss1,aging_high\nPrkce,aging_high\nCep290,aging_high\nPou4f1,aging_high\nRab2a,aging_high\nFxr2,aging_high\nRnf217,aging_high\nTcea2,aging_high\nMyh3,aging_high\n2210408I21Rik,aging_high\nPlekhm1,aging_high\nDmwd,aging_high\nAC129328.1,aging_high\nReep6,aging_high\nSncg,aging_high\nIghm,aging_high\nZfp442,aging_high\nCachd1,aging_high\nVldlr,aging_high\nEepd1,aging_high\nFut8,aging_high\nPrune2,aging_high\nHtra4,aging_high\nZranb3,aging_high\nZfp940,aging_high\nA830052D11Rik,aging_high\nSlit2,aging_high\nAk4,aging_high\nSlc8a3,aging_high\nUbe4a,aging_high\nWdr60,aging_high\nHm629797,aging_high\nPik3ip1,aging_high\nEif1b,aging_high\nHmcn1,aging_high\nPink1,aging_high\nEchdc2,aging_high\nPkhd1l1,aging_high\nArhgef17,aging_high\nNhlrc1,aging_high\nScin,aging_high\nNploc4,aging_high\nCd46,aging_high\nDmtf1,aging_high\nOtub2,aging_high\nSnai3,aging_high\nGbp10,aging_high\nSerpinb6a,aging_high\nNol8,aging_high\nPeg13,aging_high\nAnkrd6,aging_high\nTns3,aging_high\nDglucy,aging_high\nMustn1,aging_high\nRiiad1,aging_high\nDdx18,aging_high\nScaper,aging_high\nGtf2b,aging_high\nMyl2,aging_high\nLonrf1,aging_high\nArap2,aging_high\nGalc,aging_high\nAdi1,aging_high\nFn3k,aging_high\nGnl1,aging_high\nZer1,aging_high\nWnt4,aging_high\nE130308A19Rik,aging_high\nRorc,aging_high\n1700123M08Rik,aging_high\nZfp709,aging_high\nCcdc85a,aging_high\nSlc26a2,aging_high\nMap10,aging_high\nMr1,aging_high\nAtp6v1h,aging_high\nGpnmb,aging_high\nPer1,aging_high\nPtp4a3,aging_high\nMb21d2,aging_high\nGcat,aging_high\nRab6b,aging_high\nOtud3,aging_high\nSnx29,aging_high\nZcchc24,aging_high\nGaa,aging_high\nKctd13,aging_high\nLrrn1,aging_high\nCalr3,aging_high\nRhou,aging_high\nBckdhb,aging_high\nStard10,aging_high\nDnajc9,aging_high\nTrub2,aging_high\nRn7sk,aging_high\nGrina,aging_high\nSiah2,aging_high\nEif4ebp2,aging_high\nPlp1,aging_high\nProm1,aging_high\nCdh4,aging_high\nShisa3,aging_high\nUbxn6,aging_high\nFbxo21,aging_high\nCsmd3,aging_high\nFlrt1,aging_high\nEda2r,aging_high\nCog7,aging_high\nFam213a,aging_high\nRnf113a2,aging_high\nMthfs,aging_high\nKank1,aging_high\nSetdb2,aging_high\nCryl1,aging_high\nCpb1,aging_high\nAcer2,aging_high\nFbxw8,aging_high\nPdzrn3,aging_high\nCep78,aging_high\nPpp1r1a,aging_high\nKlk1,aging_high\nMeig1,aging_high\nTnnt2,aging_high\nAdcy2,aging_high\nUggt1,aging_high\nEef2,aging_high\nChia1,aging_high\nSlc12a2,aging_high\nUbxn7,aging_high\n',
    'aging_low': 'gene,role\nAdcy7,aging_low\nVkorc1,aging_low\nRet,aging_low\nAgpat5,aging_low\nCol1a2,aging_low\nMettl21c,aging_low\nCtsk,aging_low\nPtcd2,aging_low\nMrm1,aging_low\nRmdn1,aging_low\nBanf1,aging_low\nCol1a1,aging_low\nSelenoi,aging_low\nEntpd1,aging_low\nAnxa2,aging_low\nSlmap,aging_low\nCald1,aging_low\nNaa20,aging_low\nRcn3,aging_low\nLarp4b,aging_low\nTxnl4b,aging_low\nMacf1,aging_low\nIgf1,aging_low\nAhsa1,aging_low\nAga,aging_low\nSdc4,aging_low\nCol5a3,aging_low\nHomer2,aging_low\nChpf,aging_low\nCol3a1,aging_low\nItga9,aging_low\nPabpc4,aging_low\nWfdc1,aging_low\nGpr153,aging_low\nTmem39a,aging_low\nPpp1r8,aging_low\nBet1,aging_low\nSparc,aging_low\nMxra7,aging_low\nCtsh,aging_low\nSoga1,aging_low\nYipf7,aging_low\nFastkd1,aging_low\n1110012L19Rik,aging_low\nMthfr,aging_low\nMif4gd,aging_low\nUrm1,aging_low\nAdam19,aging_low\nIrs1,aging_low\nDhrs7c,aging_low\nFbn1,aging_low\nSh2b2,aging_low\nNdufaf4,aging_low\nGclm,aging_low\nPum3,aging_low\nAnxa3,aging_low\nSpast,aging_low\nSptbn1,aging_low\nHcls1,aging_low\nRdh13,aging_low\nPiezo1,aging_low\nPop4,aging_low\nXiap,aging_low\nFndc3b,aging_low\nCmpk1,aging_low\nMed23,aging_low\nAntxr1,aging_low\nRnf44,aging_low\nAdamts12,aging_low\n1110002E22Rik,aging_low\nLtbr,aging_low\nCol5a2,aging_low\nRpp30,aging_low\nLhfpl2,aging_low\nHus1,aging_low\nEid1,aging_low\nCol6a2,aging_low\nCcnl2,aging_low\nCrlf1,aging_low\nAbi3bp,aging_low\nTfrc,aging_low\nEndog,aging_low\nMtmr12,aging_low\nPkd2,aging_low\nWipf1,aging_low\nNsd1,aging_low\nGpc6,aging_low\nFilip1l,aging_low\nOlfml3,aging_low\nEif2b4,aging_low\nMrps28,aging_low\nMrps36,aging_low\nTaf7,aging_low\nFn1,aging_low\nPrelid3b,aging_low\nHacd1,aging_low\nMlf1,aging_low\nKera,aging_low\nVtn,aging_low\nSh3pxd2b,aging_low\nLy6a,aging_low\nNmnat1,aging_low\nMarcks,aging_low\nPostn,aging_low\nTln2,aging_low\nMob1a,aging_low\nLgr4,aging_low\nFut11,aging_low\nKnop1,aging_low\nSerpinf1,aging_low\nRpe,aging_low\nCilp2,aging_low\nHivep1,aging_low\nTcf12,aging_low\n2610001J05Rik,aging_low\nRbx1,aging_low\nThap2,aging_low\nSyne2,aging_low\nApobec2,aging_low\nCrybg3,aging_low\nTimm22,aging_low\nBax,aging_low\nMsl3,aging_low\nPalm,aging_low\nCol6a1,aging_low\nLamb1,aging_low\nHook3,aging_low\nZfp979,aging_low\nAno5,aging_low\nMmp14,aging_low\nNotch1,aging_low\nAgmo,aging_low\nCol5a1,aging_low\nEndod1,aging_low\nFcgr3,aging_low\nMyof,aging_low\nSnx1,aging_low\nTpm3,aging_low\nDcakd,aging_low\nUbiad1,aging_low\nKlhdc10,aging_low\nMrc2,aging_low\nIgfbp3,aging_low\nPsma3,aging_low\nRftn2,aging_low\nTram1,aging_low\nMyo18b,aging_low\nLamc1,aging_low\nCcdc61,aging_low\nAdamts2,aging_low\nAdgrl1,aging_low\nPalld,aging_low\nNedd8,aging_low\nVhl,aging_low\nClpp,aging_low\nFstl1,aging_low\nMapre1,aging_low\nBtbd7,aging_low\nRcn1,aging_low\nArhgef7,aging_low\nCtsl,aging_low\nIfngr2,aging_low\nWashc3,aging_low\nMindy2,aging_low\nGpx7,aging_low\nParva,aging_low\nPolr2f,aging_low\nSh3bgrl3,aging_low\nIlvbl,aging_low\nEmc6,aging_low\nFermt2,aging_low\nScd2,aging_low\nFndc1,aging_low\nPabpc1,aging_low\nSrpk1,aging_low\nNcbp2,aging_low\nFam136a,aging_low\nPlet1os,aging_low\nHnrnpc,aging_low\nSmox,aging_low\nOgfod3,aging_low\nLy6c1,aging_low\nNt5c3,aging_low\nMap4k4,aging_low\nHsph1,aging_low\nAsah1,aging_low\nArhgap42,aging_low\nPcolce,aging_low\nMsl1,aging_low\nFam149b,aging_low\nAlpk2,aging_low\nItih5,aging_low\nPkn2,aging_low\nBmp1,aging_low\nCr1l,aging_low\nFam171a1,aging_low\nDmac2,aging_low\nCoa3,aging_low\nPtprb,aging_low\nGmeb1,aging_low\nSt3gal5,aging_low\nLmod3,aging_low\nNup210,aging_low\nRgs5,aging_low\nSept8,aging_low\nSrp19,aging_low\nCoa7,aging_low\nRbm20,aging_low\n2700081O15Rik,aging_low\nPdia4,aging_low\nOstc,aging_low\n1810055G02Rik,aging_low\nMyhas,aging_low\nTomm5,aging_low\nPolr2m,aging_low\nSmtnl1,aging_low\nRnd3,aging_low\nDstn,aging_low\nRftn1,aging_low\nPdgfrl,aging_low\nPlxna1,aging_low\nFam120a,aging_low\nTnks2,aging_low\nIbtk,aging_low\nZbtb44,aging_low\nSft2d2,aging_low\nAfg1l,aging_low\nPapola,aging_low\nMbnl2,aging_low\nMtfp1,aging_low\nSh3d19,aging_low\nRbms3,aging_low\nCdc37l1,aging_low\nSspn,aging_low\nPdrg1,aging_low\nThbd,aging_low\nTent5a,aging_low\nSept2,aging_low\nEsd,aging_low\nMospd3,aging_low\nTmem164,aging_low\nGalnt7,aging_low\nAhnak,aging_low\nFam114a1,aging_low\nKif1b,aging_low\nKctd12,aging_low\nMmp2,aging_low\nAbhd4,aging_low\nPrkar1a,aging_low\nGrwd1,aging_low\nHikeshi,aging_low\nArfrp1,aging_low\nCommd7,aging_low\nAmmecr1,aging_low\nPicalm,aging_low\nCisd1,aging_low\nKat2a,aging_low\nFoxn2,aging_low\nCdc16,aging_low\nSlc47a1,aging_low\nC1galt1,aging_low\nTimmdc1,aging_low\nArhgap20,aging_low\nGlis2,aging_low\nPsma4,aging_low\nTmem246,aging_low\nBtbd3,aging_low\nSac3d1,aging_low\nGrasp,aging_low\nAtraid,aging_low\nTdg,aging_low\nPros1,aging_low\nMapk6,aging_low\nCldnd1,aging_low\nFam126a,aging_low\nPtgfrn,aging_low\nUbxn1,aging_low\nTnks1bp1,aging_low\nZfp777,aging_low\nCtdsp1,aging_low\nFlna,aging_low\nHras,aging_low\nEvl,aging_low\nYwhaz,aging_low\nParp14,aging_low\nMrps5,aging_low\nDnajc3,aging_low\nNsmf,aging_low\nJosd2,aging_low\nPank4,aging_low\nDhcr7,aging_low\nArhgap10,aging_low\nSki,aging_low\nMrpl40,aging_low\nKras,aging_low\nBC003965,aging_low\nTmem184c,aging_low\nS100a16,aging_low\nDnmt3a,aging_low\nTm9sf4,aging_low\n',
    'functional_markers': 'gene,role\nMyh1,functional_marker\nMyh2,functional_marker\nMyh4,functional_marker\nMyh7,functional_marker\nActn3,functional_marker\nCkm,functional_marker\nCkmt2,functional_marker\nTnnt3,functional_marker\nTnnt1,functional_marker\nTnni2,functional_marker\nTnnc2,functional_marker\nTnnc1,functional_marker\nMybpc1,functional_marker\nMybpc2,functional_marker\nMyl1,functional_marker\nMylpf,functional_marker\nMybph,functional_marker\nCasq1,functional_marker\nRyr1,functional_marker\nAtp2a1,functional_marker\nTcap,functional_marker\nMyoz1,functional_marker\nMyoz2,functional_marker\nCav3,functional_marker\nLdb3,functional_marker\nXirp2,functional_marker\nNrap,functional_marker\nSrl,functional_marker\n',
}


OUT = "/kaggle/working"
T0 = time.time()

def log(m):
    print(f"[{time.time()-T0:6.0f}s] {m}", flush=True)

IN = "/kaggle/input/dualaxis-stage4-inputs"
print("input mounts:", os.listdir("/kaggle/input") if os.path.exists("/kaggle/input") else "NO /kaggle/input", flush=True)
if os.path.exists(IN):
    print("dataset root:", os.listdir(IN), flush=True)
if not os.path.exists(os.path.join(IN, "dualaxis_bundle.py")):
    alt = None
    for root, dirs, files in os.walk("/kaggle/input"):
        if "dualaxis_bundle.py" in files:
            alt = root
            break
    if alt is None:
        raise SystemExit("dualaxis_bundle.py not found anywhere in /kaggle/input")
    IN = alt
sys.path.insert(0, IN)
from dualaxis_bundle import (norm_log, rank_score, register_delta, judge,
                             pA_one_sided, holm, cell_7_5, target_quadrant,
                             load_genesets)

GS_DIR = os.path.join(IN, "genesets_muscle")

# muscle genesets embedded byte-identical from locked stage-2 deliverables
# (kaggle_closedloop/results/muscle_axes/genesets_muscle/, commit-locked);
# dataset upload of genesets_muscle failed (local->Google blocked), so the
# kernel materializes them to /tmp and uses the unchanged load_genesets API.
GS_DIR = "/tmp/genesets_muscle"
os.makedirs(GS_DIR, exist_ok=True)
for _r, _txt in GENSET_CSVS.items():
    with open(os.path.join(GS_DIR, _r + ".csv"), "w", encoding="utf-8") as _fh:
        _fh.write(_txt)
log(f"muscle genesets materialized to {GS_DIR}")
REF_SPANS = {"aging": 2340.2, "maturation": 6858.6, "functional_markers": 2197.4}

# ---- download & extract RAW tar (3.2 Mb, per-sample featureCounts TXT) ----
URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132129/suppl/GSE132129_RAW.tar"
TAR = "/tmp/GSE132129_RAW.tar"
if not os.path.exists(TAR):
    log(f"download {URL}")
    with requests.get(URL, stream=True, timeout=3600) as resp:
        resp.raise_for_status()
        with open(TAR, "wb") as fh:
            for c in resp.iter_content(1 << 20):
                fh.write(c)
log(f"tar size: {os.path.getsize(TAR)}")
EX = "/tmp/raw"
os.makedirs(EX, exist_ok=True)
with tarfile.open(TAR) as tf:
    members = tf.getmembers()
    log(f"tar members: {len(members)}; first: {[m.name for m in members[:5]]}")
    tf.extractall(EX)

files = sorted(os.listdir(EX))
log(f"extracted: {len(files)} files; e.g. {files[:5]}")

def parse_fname(fname):
    # actual format (v1 log): GSM####_OM-PEG1-muscle.count.txt.gz
    m = re.match(r"(GSM\d+)_(OM-PEG|OM-QUE)(\d*)[-_](.+?)(\.count)?(\.txt\.gz|\.txt|\.csv\.gz|\.csv)$",
                 fname, flags=re.I)
    if m:
        return m.group(2), f"{m.group(2)}{m.group(3)}_{m.group(1)}", m.group(4)
    return None, None, None

def load_counts_table(path):
    df = pd.read_csv(path, sep="\t", index_col=None, compression="infer", comment="#")
    if df.shape[1] < 2:
        raise SystemExit(f"{path}: unexpected shape {df.shape}, cols={list(df.columns)[:6]}")
    num_cols = []
    for c in df.columns[1:]:
        v = pd.to_numeric(df[c], errors="coerce")
        if v.notna().sum() > 0.5 * len(df):
            num_cols.append(v.fillna(0))
    if not num_cols:
        raise SystemExit(f"{path}: no numeric column; head:\n{df.head(3)}")
    val = None
    for v in reversed(num_cols):
        if float(v.sum()) > 0:
            val = v
            break
    if val is None:
        raise SystemExit(f"{path}: all numeric columns sum to 0; head:\n{df.head(3)}")
    return df.iloc[:, 0].astype(str), val

series = {}
tissues = {}
for f in files:
    grp, key, tissue = parse_fname(f)
    if grp is None:
        log(f"unparsed filename skipped: {f}")
        continue
    genes, vals = load_counts_table(os.path.join(EX, f))
    s = pd.Series(vals.values, index=genes.values)
    if s.index.duplicated().any():
        s = s.groupby(level=0).sum()
    series[key] = s
    tissues[key] = tissue
    log(f"{f} -> {key} [{tissue}]: n={len(s)}, sum={vals.sum():.0f}")

cnt = pd.DataFrame(series).fillna(0)
log(f"assembled counts: {cnt.shape}")
mus = [c for c in cnt.columns if tissues[c].lower().startswith("muscle")]
if len(mus) != 6:
    raise SystemExit(f"expected 6 muscle samples, got {mus}")
EXPECT = {"OM-PEG": 3, "OM-QUE": 3}
for g, n in EXPECT.items():
    got = sum(1 for c in mus if re.match(rf"{g}\d+_", c))
    if got != n:
        raise SystemExit(f"group {g}: expected {n}, got {got}")

# Ensembl -> symbol if needed
if any(g.startswith("ENSMUSG") for g in cnt.index):
    def map_symbols(ids, batch=1000):
        out = {}
        for k in range(0, len(ids), batch):
            chunk = ids[k:k + batch]
            for attempt in range(5):
                try:
                    r = requests.post("https://mygene.info/v3/query",
                                      json={"q": chunk, "scopes": "ensembl.gene",
                                            "fields": "symbol", "species": "mouse"},
                                      timeout=120)
                    r.raise_for_status()
                    for hit in r.json():
                        q, sym = hit.get("query"), hit.get("symbol")
                        if q and sym:
                            out.setdefault(str(q), str(sym))
                    break
                except Exception as e:
                    log(f"mygene batch {k} attempt {attempt+1} failed: {e}")
                    time.sleep(5 * (attempt + 1))
            else:
                raise SystemExit(f"mygene batch {k} failed after retries")
            log(f"mygene mapped {k + len(chunk)}/{len(ids)}")
        return out
    sym_map = map_symbols(list(cnt.index))
    log(f"mapped {len(sym_map)}/{cnt.shape[0]} Ensembl IDs")
    cnt.index = [sym_map.get(g, g) for g in cnt.index]
    cnt = cnt.groupby(level=0).sum()
    log(f"after symbol aggregation: {cnt.shape}")

# ---- scoring: muscle axis only ----
gs = load_genesets(GS_DIR)
genes = list(cnt.index)
cov = gs.coverage(genes)
log(f"coverage: {cov}")
if min(cov.values()) < 5:
    raise SystemExit(f"geneset coverage too low: {cov}")
mat_log = norm_log(cnt[mus].values.astype(np.float32)).astype(np.float64)
S = {ax: rank_score(mat_log, genes, hi, lo) for ax, hi, lo in gs.axes()}
cols = mus
sample_lookup = {c: i for i, c in enumerate(cols)}

trt_cols = sorted([c for c in cols if re.match(r"OM-QUE\d+_", c)])
ctrl_cols = sorted([c for c in cols if re.match(r"OM-PEG\d+_", c)])
reg = {ax: register_delta(np.asarray(S[ax])[[sample_lookup[c] for c in ctrl_cols]],
                          REF_SPANS[ax]) for ax in REF_SPANS}
if any(reg[ax]["sigma0"] == 0 for ax in reg):
    raise SystemExit("sigma0=0 -> degenerate scores")

rows, pA_raw = [], []
for c in trt_cols:
    i = sample_lookup[c]
    row = {"sample": c}
    for ax, k in (("aging", "A"), ("maturation", "M"), ("functional_markers", "F")):
        delta = float(S[ax][i] - np.mean([S[ax][sample_lookup[x]] for x in ctrl_cols]))
        dec, hw, p2 = judge(delta, reg[ax]["sigma0"], reg[ax]["df"], reg[ax])
        row[f"score_{k}"] = float(S[ax][i])
        row[f"delta_{k}"] = delta
        row[f"dec_{k}"] = dec
        if k == "A":
            row["pA_one_sided"] = pA_one_sided(delta, reg[ax]["sigma0"], reg[ax]["df"])
            pA_raw.append(row["pA_one_sided"])
    rows.append(row)
hol = holm(pA_raw)
for r, h in zip(rows, hol):
    r["pA_holm"] = float(h)
quad = []
for r in rows:
    neg_sig = bool(r["pA_holm"] < 0.05 and r["delta_A"] < 0)
    cell = cell_7_5(r["dec_M"]["bio"] == "equivalent",
                    not (r["delta_F"] < 0 and r["dec_F"]["bio"] == "not_equivalent"))
    for d in ("noise", "mid", "bio"):
        dM_within = r["dec_M"][d] == "equivalent"
        dF_notdown = True if (r["dec_F"][d] == "equivalent" or
                              (r["dec_F"][d] == "not_equivalent" and r["delta_F"] >= 0)) else \
                     (None if r["dec_F"][d] == "insufficient_power" else False)
        quad.append({
            "sample": r["sample"], "delta": d,
            "deltaA_negative_significant": neg_sig,
            "deltaA_raw_p": r["pA_one_sided"], "pA_holm": r["pA_holm"],
            "deltaM": r["dec_M"][d], "deltaF": r["dec_F"][d],
            "dM_within": dM_within, "dF_not_decreased": dF_notdown,
            "target_quadrant": False if dF_notdown is None else target_quadrant(neg_sig, dM_within, dF_notdown),
            "cell_7_5_bio": cell,
        })
prim_rows = [q for q in quad if q["delta"] == "bio"]
summary = {
    "dataset": "GSE132129",
    "label": "quercetin (single agent, senolytic proxy, downgraded evidence; user gate 2026-12-11)",
    "tissue": "skeletal muscle bulk RNA-seq (aged C57BL/6J males; no young arm in series)",
    "ref_spans": REF_SPANS, "coverage": cov,
    "arms": {"QUE_vs_PEG_SKM": {
        "treated": trt_cols, "controls": ctrl_cols, "delta_registration": reg,
        "samples": [{k: (json.dumps(v, default=float) if isinstance(v, dict) else v)
                     for k, v in r.items()} for r in rows],
        "quadrant": quad,
        "target_hits": int(sum(1 for q in prim_rows if q["target_quadrant"])),
        "deltaA_neg_sig": int(sum(1 for q in prim_rows if q["deltaA_negative_significant"])),
        "dM_within_bio": int(sum(1 for q in prim_rows if q["dM_within"])),
        "cells_7_5_bio": {k: sum(1 for q in prim_rows if q["cell_7_5_bio"] == k)
                          for k in set(q["cell_7_5_bio"] for q in prim_rows)},
    }},
}
os.makedirs(f"{OUT}/QUE_vs_PEG_SKM", exist_ok=True)
pd.DataFrame(summary["arms"]["QUE_vs_PEG_SKM"]["samples"]).to_csv(
    f"{OUT}/QUE_vs_PEG_SKM/samples.csv", index=False)
pd.DataFrame(summary["arms"]["QUE_vs_PEG_SKM"]["quadrant"]).to_csv(
    f"{OUT}/QUE_vs_PEG_SKM/quadrant.csv", index=False)
with open(f"{OUT}/f3_batchC_summary.json", "w") as fh:
    json.dump(summary, fh, indent=1)

log(f"DONE: hits={summary['arms']['QUE_vs_PEG_SKM']['target_hits']} "
    f"negSig={summary['arms']['QUE_vs_PEG_SKM']['deltaA_neg_sig']} "
    f"dMwithin={summary['arms']['QUE_vs_PEG_SKM']['dM_within_bio']}")
