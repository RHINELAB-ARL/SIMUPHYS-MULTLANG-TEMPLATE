within PhysSim;
package Systems "FMI-Exportable Coupled Physical Systems"
  extends Modelica.Icons.Package;

  model CoupledThermoMechanical "Damped Oscillator Coupled to Lumped Thermal Mass"
    import SI = Modelica.Units.SI;
    parameter SI.Mass m = 1.0;
    parameter SI.TranslationalSpringConstant k = 25.0;
    parameter SI.TranslationalDampingConstant c = 0.8;
    parameter SI.HeatCapacity C_th = 20.0;
    parameter SI.ThermalConductance G_amb = 0.5;
    parameter SI.Temperature T_amb = 293.15;

    input SI.Force F_ext(start=0.0) "External mechanical forcing";
    output SI.Position x_out "Displacement output";
    output SI.Temperature T_out "Node temperature output";

    SI.Position x(start=1.0, fixed=true);
    SI.Velocity v(start=0.0, fixed=true);
    PhysSim.Components.LumpedThermalNode thermal(
      C=C_th,
      G_amb=G_amb,
      T_amb=T_amb,
      T0=T_amb
    );
  equation
    v = der(x);
    m * der(v) + c * v + k * x = F_ext;
    thermal.heatPort.Q_flow = c * v * v;
    x_out = x;
    T_out = thermal.T;
    annotation (experiment(StartTime=0.0, StopTime=20.0, Tolerance=1e-6));
  end CoupledThermoMechanical;

end Systems;
