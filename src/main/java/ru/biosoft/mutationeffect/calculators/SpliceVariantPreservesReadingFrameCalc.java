package ru.biosoft.mutationeffect.calculators;

import java.util.List;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.VariantAttribute;
import ru.biosoft.mutationeffect.VariantAttributeCalculator;
import ru.biosoft.mutationeffect.calculators.CrypticSpliceSiteCalc.CrypticSpliceSite;
import ru.biosoft.mutationeffect.calculators.DisruptedSpliceSiteCalc.DisruptedSpliceSite;
import ru.biosoft.mutationeffect.calculators.ExonSkippingCalc.ExonSkipping;

public class SpliceVariantPreservesReadingFrameCalc extends VariantAttributeCalculator {

	public static final String ATTR_NAME = "SpliceVariantPreservesReadingFrame";//boolean
	
	
	@Override
	public void init(AppContext context) throws Exception {
		require(ExonSkippingCalc.ATTR_NAME);
		require(DisruptedSpliceSiteCalc.ATTR_NAME);
		require(CrypticSpliceSiteCalc.ATTR_NAME);
	}
	
	@Override
	public void calculate(Variant v, Result r) throws Exception {
		List<DisruptedSpliceSite> spliceSites = r.getAll(DisruptedSpliceSiteCalc.ATTR_NAME, DisruptedSpliceSite.class);
		for(DisruptedSpliceSite dss : spliceSites )
		{
			boolean result = isPreserveReadingFrame(dss);
			r.variantAttributes.add(new VariantAttribute<>(ATTR_NAME, result));
			dss.preservesReadingFrame = result;
		}
	}
	
	@Override
	public String[] getCalculatedAttributeNames() {
		return new String[] {ATTR_NAME};
	}
	
	public boolean isPreserveReadingFrame(DisruptedSpliceSite dss) {
		if(!dss.isDisrupted)
			//original splice site still functional, nothing changed
			return true;
		
		ExonSkipping exonSkipping = dss.exonSkipping;
		
		if (exonSkipping.occurs)
			return exonSkipping.skippedCodingLength % 3 == 0;
		
		CrypticSpliceSite css = dss.crypticSpliceSite;
		if (css.exists)
			return (css.pos - dss.refseq_start) % 3 == 0;
		
		//either exonSkipping or cryptic splice site usage should happens
		throw new AssertionError();
	}

}
