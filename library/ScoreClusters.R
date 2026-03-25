# Store function here to save space in rmd file. 

ScoreClusters <- function(seurat, 
                          filename = "./cluster_score.pdf",
                          reduction_method = "umap", clusters = "seurat_clusters", 
                          plot_tissue = FALSE, x_crop = NULL, y_crop = NULL, image_name = "slice1.polygons"){
  # List all genes
  gene_sets <- list(
    retinal_progenitor = c('Fgf15', 'Pclaf', 'Top2a', 'Hes1', 'Zfp36l1', 'Id2', 'Cenpf', 'Itm2a', 'Plagl1', 'Spc25', 'Birc5', 'Ube2c', 'Rrm2', 'Smc4', 'Id1', 'Cdca3', 'Vsx2', 'Cdca8', 'Lockd', 'Espn', 'Gmnn', 'Fgf3', 'Nusap1', 'Sox2', 'Dtl', 'Cox4i2', 'Usp1', 'Dnajc9', 'Ndufa4l2', 'Ccna2', 'Smc2', 'Lig1', 'Myb', 'Cenpa', 'Rpa2', 'Slc1a3', 'Nr2e1', 'Col9a1', 'Mki67', 'Prdx4', 'Hat1', 'Spc24', 'Cdk1', 'Prc1', 'Hist1h4i', 'Cdca7', 'Pbk'),
    neurogenic = c('Atoh7', 'Dlx2', 'Dlx1', 'Mfng', 'Rassf4', 'Pou4f2', 'Insm2', 'Ppp1r14a', 'Isl1', 'Plk3', 'Rab15', 'Igfbpl1', 'Miat', 'Rgs16', 'Btbd17', 'Elavl4', 'Gal', 'Igfbp5', 'Selenom'),
    retinal_ganglion = c('Sncg', 'Gap43', 'Nefl', 'Ebf1', 'Nefm', 'Ina', 'Stmn3', 'Gng3', 'Pou6f2', 'Elavl4', 'S100a10', 'Mapt', 'Isl1', 'Igfbpl1', 'Snca', 'Snhg11', 'Islr2', 'Crmp1', 'Stmn4', 'Dcx', 'Pcsk1n', 'Rbpms', 'Pou4f1', 'Ebf3', 'Ly6h', 'Nrn1', 'Nsg2', 'Apbb2', 'Tppp3', 'Syt4', 'Gng2', 'Cdk5r1', 'Akap7', 'Tubb2a', 'Nhlh2', 'Gnao1', 'Stx7', 'Tubb4a', 'Kif5c', 'Tmeff1', 'Rbfox2', 'Syt13', 'Zfhx3', 'Rbpms2', 'Rac3', 'L1cam', 'Rab6b', 'Cntn2', 'Dusp26', 'Nell2'),
    cone = c('Gngt2', 'Neurod1', 'Otx2', 'Thrb', 'Meis2', 'Fabp7', 'Pik3r1', 'Crx', 'Tmem158', 'Neurod4', 'Lypd1', 'Pdc', 'Prdm1', 'Mfap4', 'Chgb', 'Cplx2', 'Gm4792', 'Gnb3', 'Cntn1', 'Ankrd33b', 'Cplx3', 'D930028M14Rik', 'Shisa2', 'Unc119', 'Platr17', 'Pgm2', 'Rpgrip1', 'Pgc', 'Btbd17', 'Snap25', 'Lrp1b', 'Samsn1', 'Syp', 'C1qtnf12', 'Grina', 'Rxrg', 'Slc1a2', 'Rbp4', 'Elovl4', 'Klc3', 'Ctsf', 'Lcorl', 'Cngb3', 'Dmd', 'Cadm3', 'Tulp1', 'Samd11', 'Vps37b', 'Dll3', 'Ccdc136'),
    amacrine = c('Tfap2b', 'Ptf1a', 'Nrxn3', 'Slc1a6', 'Prdm13', 'Tfap2a', 'Cldn5', 'Pmfbp1', 'Krt73', 'P2rx1', 'Cabp1', 'Aplp1', 'Chodl', 'Nupr1', 'Celf3', 'Nhlh2', 'Gm28050', 'Mir124a-1hg', 'Stxbp1', 'Runx1t1', 'Bcl11a', 'Calb2', 'Gamt', 'Csdc2', 'Ndrg1', 'Tshz2', 'Dpysl4', 'E130218I03Rik', 'Hmx1', 'Igfbp5', 'Msra', 'Gpm6a', 'Pde4d', 'Rassf4', 'Nkain4', 'Prox1', 'Tubb2a', 'Pou3f1', 'Rasgef1b'),
    endothelial = c('Igfbp7', 'Col4a1', 'H19', 'Plvap', 'Col4a2', 'Cdh5', 'Egfl7', 'Cd34', 'Mgp', 'Cldn5', 'Sat1', 'Gng11', 'Col18a1', 'Eng', 'Eva1b', 'Ramp2', 'Bgn', 'Hspg2', 'S100a11', 'Ecscr', 'Plxnd1', 'Emcn', 'Lgals1', 'Igfbp3', 'Pecam1', 'Cd93', 'Rgs5', 'Cnn2', 'Col3a1', 'Ptp4a3', 'Col1a2', 'Gja4', 'Esam', 'Ppic', 'Sparcl1', 'Tie1', 'Anxa2', 'Efna1', 'Anxa3', 'Col15a1', 'Gja1', 'Icam2', 'Flt1', 'Nid1', 'B2m', 'Dkk2', 'Elk3', 'Slc9a3r2', 'Mcam', 'Ecm1'),
    erythrocytes = c('Hbb-y', 'Hba-x', 'Alas2', 'Gypa', 'Hbb-bh1', 'Car2', 'Blvrb', 'Mt1', 'Fech', 'Ube2l6', 'Pnpo', 'Fam210b', 'Mt2', 'Trim10', 'Slc25a37', 'Creg1', 'Tmcc2', 'Fam46c', 'Ncoa4'),
    astrocytes = c('Dlk1', 'AC154683', 'Pax2', 'Wnt8b', 'Nkx6-1', 'Ntn1', 'Wif1', 'Cartpt', 'Pcp4l1', 'Nfia', 'Cdh6', 'Wnt7b', 'Zic4', 'Igfbp5', 'Fabp7', 'Ccnd2', 'Acot1', 'Mgst1', 'Slc5a3', 'Nfib', 'Zic1', 'Fgf8', 'H19', 'Maf', 'B2m', 'Mrps6', 'Gsta4', 'Sema5a', 'Fos', 'Hacd2', 'Pdpn', 'Sox9', 'Nr2f2', 'Gpm6b', 'Id4'),
    lens_fiber = c('Cryba1', 'Cryge', 'Cryab', 'Cryba2', 'Crygc', 'Crygd', 'Crygn', 'Igfbp7', 'Lim2', 'Ccnd2', 'Gja8', 'H19', 'Maf', 'Grifin', 'Htra3', 'Mip', 'Gja3', 'R3hdml', 'Crygs', 'Lix1', 'Nid1', 'Pitx3', 'Col4a1', 'Crim1', 'Prox1', 'Ezr', 'Bfsp2', 'Capn3', 'Tmem40', 'Col6a3', 'Hspb2', 'Slc7a11', 'Col4a2', 'Aldh1a1', 'Sfrp1', 'Pmp22', 'Hmga2', 'Gstm1', 'Cryba4', 'Ssx2ip', 'Nupr1', 'Crybb1', 'Phgdh', 'Peg3', 'Crygb', 'Crygf', 'Cryga')
  )
  
  pdf(filename, width = 16, height = 8)
  for (cell_type in names(gene_sets)){
    genes <- gene_sets[[cell_type]]
    genes <- genes[genes %in% getGenes(seurat)]
    seurat <- AddModuleScore(object = seurat, features = list(genes), name = paste0(cell_type,'_score'))
    
    if (!plot_tissue) {
      # UMAP/TSNE/etc. feature map
      fp <- FeaturePlot(seurat, features = paste0(cell_type, "_score1"), reduction = reduction_method, label = TRUE)
    } else {
      # Spatial feature map with optional cropping
      fp <- SpatialFeaturePlot(
        seurat,
        images = image_name,
        features = paste0(cell_type, "_score1"),
        plot_segmentations = TRUE,
        pt.size.factor = 0.5,
        stroke = 0.1,
        crop = TRUE
      )
      # Apply crop window if both x/y provided
      if (!is.null(x_crop) && length(x_crop) == 2 && !is.null(y_crop) && length(y_crop) == 2) {
        fp <- fp + coord_sf(xlim = x_crop, ylim = y_crop, expand = FALSE)
      }
    }
    
    vp <- VlnPlot(seurat, features = paste0(cell_type, "_score1"), group.by = clusters, pt.size = 0)
    grid.arrange(fp, vp, ncol = 2)
  }
  dev.off()
}
