# Output map

| Item | Output | Active generator / source |
|---|---|---|
| Tables 1–2 | tables/table1_input_matrix.csv, table2_input_matrix.csv | export_final_tables.py; input matrices |
| Table 3 | tables/table3.csv | export_final_tables.py; results/bic.csv |
| Table 4 | tables/table4.csv | export_final_tables.py; assignments and reference group definitions |
| Tables 5,7 | tables/table5.csv, table7.csv | export_final_tables.py; saved posterior draws |
| Table 6 | tables/table6.csv | export_final_tables.py; saved table6_refits.csv |
| Figures 4,5,8–10 | figures/figure04_verified.png etc. | plot_verified_figures.py; saved artwork |
| Figure 6 | figures/figure06_verified.png | plot_spectral_verified.py; saved artwork |
| Figure 7 | figures/Figure7_corrected.png | plot_figure7_final.py |
| Figure 11 | figures/Figure11_final_600dpi.png | prepare_final_figures.py; plot_figure11_final.py |
| Figure 12 | figures/Figure12_final_600dpi.png | prepare_final_figures.py; plot_figure12_final.py |

The final-outputs mode regenerates only Tables 1–7 and Figures 7, 11, 12. Figures 4–6 and 8–10 require separate validation of their plotting route. Figures 1–3 are outside the computational reproduction scope.
