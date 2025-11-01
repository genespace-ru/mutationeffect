package ru.biosoft.mutationeffect;

import java.util.ArrayList;
import java.util.List;

import ru.biosoft.mutationeffect.calculators.CrypticSpliceSiteCalc;
import ru.biosoft.mutationeffect.calculators.DisruptedSpliceSiteCalc;
import ru.biosoft.mutationeffect.calculators.ExonSkippingCalc;
import ru.biosoft.mutationeffect.calculators.FunctionalRegion;
import ru.biosoft.mutationeffect.calculators.LOFAreFrequentInPopulationCalc;
import ru.biosoft.mutationeffect.calculators.NMDCalc;
import ru.biosoft.mutationeffect.calculators.PVS1Calc;
import ru.biosoft.mutationeffect.calculators.PercentOfProteinRemoved;
import ru.biosoft.mutationeffect.calculators.PercentOfProteinRemovedBySpliceVariant;
import ru.biosoft.mutationeffect.calculators.SpliceVariantIsCriticalToProteinFunction;
import ru.biosoft.mutationeffect.calculators.SpliceVariantLeadsToNMDCalc;
import ru.biosoft.mutationeffect.calculators.SpliceVariantPreservesReadingFrameCalc;
import ru.biosoft.mutationeffect.calculators.StartLoss;
import ru.biosoft.mutationeffect.calculators.vep.VEPCalculator;

public class CalculatorRegistry {
	public List<VariantAttributeCalculator> getCalculators()
	{
		List<VariantAttributeCalculator> result = new ArrayList<>();
		result.add(new VEPCalculator());
		result.add(new CrypticSpliceSiteCalc());
		result.add(new DisruptedSpliceSiteCalc());
		result.add(new ExonSkippingCalc());
		result.add(new FunctionalRegion());
		result.add(new LOFAreFrequentInPopulationCalc());
		result.add(new NMDCalc());
		result.add(new PercentOfProteinRemoved());
		result.add(new PercentOfProteinRemovedBySpliceVariant());
		result.add(new SpliceVariantIsCriticalToProteinFunction());
		result.add(new SpliceVariantLeadsToNMDCalc());
		result.add(new SpliceVariantPreservesReadingFrameCalc());
		result.add(new StartLoss());
		result.add(new PVS1Calc());
		return result;
	}
}
