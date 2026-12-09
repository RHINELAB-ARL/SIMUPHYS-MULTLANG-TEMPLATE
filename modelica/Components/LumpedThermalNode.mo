within PhysSim.Components;
model LumpedThermalNode "Lumped Thermal Capacitance with Convective Cooling"
  import SI = Modelica.Units.SI;
  parameter SI.HeatCapacity C = 50.0 "Thermal capacitance";
  parameter SI.ThermalConductance G_amb = 1.5 "Ambient convective conductance";
  parameter SI.Temperature T_amb = 293.15 "Ambient temperature";
  parameter SI.Temperature T0 = 293.15 "Initial temperature";

  PhysSim.Interfaces.ThermalPort1D heatPort;
  SI.Temperature T(start=T0, fixed=true) "Node temperature";
equation
  T = heatPort.T;
  C * der(T) = heatPort.Q_flow - G_amb * (T - T_amb);
end LumpedThermalNode;
