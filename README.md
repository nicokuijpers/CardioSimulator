# CardioSimulator
Simulator of heart and circulation to investigate the effect of
mechano-electrical coupling (MEC).

## Example (see Reference 8)

The entire systemic and pulmonary circulations are represented,
including mechanical and hemo-dynamical interaction between the left ventricle (LV)
and the right ventricle (RV).
Electromechanical behavior of RV free wall (RVfw), septum, and LVfree wall (LVfw) are
each modeled by a number of segments that are mechanically and electrically coupled 
in series. Contractile force is related to intracellular calcium concentration
and sarcomerelength. Mechano-electrical coupling (MEC) is incorporated by adjusting
L-type calcium current when external work of a segment is below or above the target value. 
This procedure is repeated each cardiac cycle until external work reaches the 
target or the limits of adaptation are reached. 
CE = contractile elastic element; SE = series elastic element; 
PE = parallel elastic element.

Here is a schematic overview of the model: ![overview](assets/figKuijpers1.pdf)

## Code base
The program is written in C++. Development started in 1999 and lasted till 2013. Recently, a Display class
was added based on SFML. 
The code base is in folder [CircCardioSim](https://github.com/nicokuijpers/CardioSimulator/tree/main/CircCardioSim)

To build the code: clone or download this repository and install SFML.
Then go to directory CircCardioSim and type:<br>
cmake -S . -B build<br>
cmake --build build<br>

## References

1. Kuijpers NHL, Keldermann RH, Arts T, Hilbers PAJ. Computer simulations of successful defibrillation in decoupled and non-uniform cardiac tissue. *Europace*. 2005;7(Suppl 2):S166–S177. doi: [10.1016/j.eupc.2005.03.021](https://doi.org/10.1016/j.eupc.2005.03.021). PMID: [16102514](https://pubmed.ncbi.nlm.nih.gov/16102514/).

2. Kuijpers NHL, Keldermann RH, ten Eikelder HMM, Arts T, Hilbers PAJ. The role of the hyperpolarization-activated inward current If in arrhythmogenesis: a computer model study. *IEEE Trans Biomed Eng*. 2006;53(8):1499–1511. doi: [10.1109/TBME.2006.877801](https://doi.org/10.1109/TBME.2006.877801). PMID: [16916084](https://pubmed.ncbi.nlm.nih.gov/16916084/).

3. Kuijpers NHL, ten Eikelder HMM, Bovendeerd PHM, Verheule S, Arts T, Hilbers PAJ. Mechanoelectric feedback leads to conduction slowing and block in acutely dilated atria: a modeling study of cardiac electromechanics. *Am J Physiol Heart Circ Physiol*. 2007;292(6):H2832–H2853. doi: [10.1152/ajpheart.00923.2006](https://doi.org/10.1152/ajpheart.00923.2006). PMID: [17277026](https://pubmed.ncbi.nlm.nih.gov/17277026/).

4. Kuijpers NHL, ten Eikelder HMM, Bovendeerd PHM, Verheule S, Arts T, Hilbers PAJ. Mechanoelectric feedback as a trigger mechanism for cardiac electrical remodeling: a model study. *Ann Biomed Eng*. 2008;36(11):1816–1835. doi: [10.1007/s10439-008-9559-z](https://doi.org/10.1007/s10439-008-9559-z). PMID: [18777211](https://pubmed.ncbi.nlm.nih.gov/18777211/).

5. Kuijpers NHL, Potse M, van Dam PM, ten Eikelder HMM, Verheule S, Prinzen FW, et al. Mechanoelectrical coupling enhances initiation and affects perpetuation of atrial fibrillation during acute atrial dilation. *Heart Rhythm*. 2011;8(3):429–436. doi: [10.1016/j.hrthm.2010.11.020](https://doi.org/10.1016/j.hrthm.2010.11.020). PMID: [21075218](https://pubmed.ncbi.nlm.nih.gov/21075218/).

6. Kuijpers NHL, Hermeling E, Bovendeerd PHM, Delhaas T, Prinzen FW. Modeling cardiac electromechanics and mechanoelectrical coupling in dyssynchronous and failing hearts: insight from adaptive computer models. *J Cardiovasc Transl Res*. 2012;5(2):159–169. doi: [10.1007/s12265-012-9346-y](https://doi.org/10.1007/s12265-012-9346-y). PMID: [22271009](https://pubmed.ncbi.nlm.nih.gov/22271009/).

7. Hermeling E, Delhaas T, Prinzen FW, Kuijpers NHL. Mechano-electrical feedback explains T-wave morphology and optimizes cardiac pump function: insight from a multi-scale model. *Prog Biophys Mol Biol*. 2012;110(2–3):359–371. doi: [10.1016/j.pbiomolbio.2012.07.008](https://doi.org/10.1016/j.pbiomolbio.2012.07.008). PMID: [22835663](https://pubmed.ncbi.nlm.nih.gov/22835663/).

8. Kuijpers NHL, Hermeling E, Lumens J, ten Eikelder HMM, Delhaas T, Prinzen FW. Mechano-electrical coupling as framework for understanding functional remodeling during LBBB and CRT. *Am J Physiol Heart Circ Physiol*. 2014;306(12):H1644–H1659. doi: [10.1152/ajpheart.00689.2013](https://doi.org/10.1152/ajpheart.00689.2013). PMID: [24748591](https://pubmed.ncbi.nlm.nih.gov/24748591/).

9. Gharaviri A, Verheule S, Eckstein J, Potse M, Kuklik P, Kuijpers NHL, Schotten U. How disruption of endo-epicardial electrical connections enhances endo-epicardial conduction during atrial fibrillation. *Europace*. 2017;19(2):308–318. doi: [10.1093/europace/euv445](https://doi.org/10.1093/europace/euv445). PMID: [28175261](https://pubmed.ncbi.nlm.nih.gov/28175261/).

10. Gharaviri A, Verheule S, Eckstein J, Potse M, Krause R, Auricchio A, Kuijpers NHL, Schotten U. Effect of Na+-channel blockade on the three-dimensional substrate of atrial fibrillation in a model of endo-epicardial dissociation and transmural conduction. *Europace*. 2018;20(Suppl 3):iii69–iii76. doi: [10.1093/europace/euy236](https://doi.org/10.1093/europace/euy236). PMID: [30476060](https://pubmed.ncbi.nlm.nih.gov/30476060/).

11. Kuijpers, NHL. Cardiac electrophysiology and mechanoelectric feedback: modeling and simulation. *PhD Thesis Eindhoven University of Technology, Dept Biomedical Engineering*. 2008. doi: [10.6100/IR634464](https://pure.tue.nl/ws/files/2983273/200810796.pdf).
