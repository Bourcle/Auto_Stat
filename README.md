# Auto_BI_Module
Code repository to manage automation code for bioinformatics

### Code consist
#### 1. Statistics_Policy.py
   - Null Padding : It replaces Null to median if the row have only one Null. Otherwise, the situation with two Null in the row, it replaces the observation to Null.
   - Global Normalization : Do global Normalization and multiply 1000000 to avoid the negative value for the log normalization
   - Coefficient variant filter : Filter out if row have coefficient varant value over 30 even they are normalized.
   - Log Normalization : Log2 Normalization.
   - Median Tendency Normalization : Adjust other values according to the median of the first value of each groups.
   - Save Preprocessed dataframe
  
#### 2. Statistic_visual.py
   - Venn Diagram
   - Box Plot
   - Correlation Heatmap
   - PCA Plot
  
#### 3. Cluster_analysis.py
   - Cluster Heatmap : Make cluster heatmap with row wise z-score
  
#### 4. DEP_analysis.py
   - Get Fold change and p-value : Get Fold change and p-value of specific group compare to the control same on p-value
   - Save Foldchange & p-value dataframe
  
#### 5. DEP_visual.py
   - VolcanoPlot : Make Volcano Plot with cut-off 1.5 FC and 0.05 of p-value.
   - (MA Plot) : Draw MA Plot if the dataset can't get p-value.
  
#### 6. GO_analysis.py
   - Go_term dataframe : Do Go-analysis with up regulated gene list and down regulated gene list each based on kegg 2021 human database
  
#### 7. GO_visual.py
   - Bar Plot : Draw Bar plot with x axis by -log10 of p-value and y axis by term. It display highest 10 -log10 p-value from up regulated gene list and highest 10 -log10 p-value from down regulated gene list.
  
#### 8. PIP_analysis.py
   - PIP data frame : Do protein-protein interaction analysis via string database with protein list under 0.05 of p-value. It contains hub count value to easily find the hub protein.
  
#### 9. PIP_visual.py
   - Network Plot : Networkx module works to visualize PIP information and it demonstrates its foldchange via color.
