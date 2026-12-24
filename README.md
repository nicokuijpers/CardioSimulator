# CardioSimulator
Simulator of heart and circulation to investigate the effect of
mechano-electrical coupling (MEC).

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

The code base can be in folder [CircCardioSim](https://github.com/nicokuijpers/CardioSimulator/tree/main/CircCardioSim)

