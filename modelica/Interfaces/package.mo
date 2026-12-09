within PhysSim;
package Interfaces "Physical Connectors and Partial Models"
  extends Modelica.Icons.InterfacesPackage;

  connector ThermalPort1D "1D Acausal Heat Port"
    Modelica.Units.SI.Temperature T "Port temperature";
    flow Modelica.Units.SI.HeatFlowRate Q_flow "Heat flow rate into component";
  end ThermalPort1D;

  partial model PartialTwoPortThermal "Partial 1D Thermal Component"
    ThermalPort1D port_a;
    ThermalPort1D port_b;
  end PartialTwoPortThermal;

end Interfaces;
