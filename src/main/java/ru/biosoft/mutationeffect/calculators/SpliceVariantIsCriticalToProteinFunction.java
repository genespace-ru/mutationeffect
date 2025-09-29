package ru.biosoft.mutationeffect.calculators;

import java.util.List;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.VariantAttribute;
import ru.biosoft.mutationeffect.VariantAttributeCalculator;
import ru.biosoft.mutationeffect.calculators.DisruptedSpliceSiteCalc.DisruptedSpliceSite;

public class SpliceVariantIsCriticalToProteinFunction extends VariantAttributeCalculator {

	public static final String ATTR_NAME = "SpliceVariantIsCriticalToProteinFunction";
	
	private AppContext context;
	
	@Override
	public void init(AppContext context) throws Exception {
		this.context = context;
		require(ExonSkippingCalc.ATTR_NAME);
		require(DisruptedSpliceSiteCalc.ATTR_NAME);
		require(CrypticSpliceSiteCalc.ATTR_NAME);
	}

	@Override
	public void calculate(Variant v, Result r) throws Exception {
		List<DisruptedSpliceSite> spliceSites = r.getAll(DisruptedSpliceSiteCalc.ATTR_NAME);
		for(DisruptedSpliceSite dss : spliceSites )
		{
			FunctionalRegion.Result res = isCriticalToProteinFunctionDetail(v, dss);
			r.variantAttributes.add(new VariantAttribute<>(ATTR_NAME, res));
		}
	}

	@Override
	public String[] getCalculatedAttributeNames() {
		return new String[] {ATTR_NAME};
	}


	private FunctionalRegion.Result isCriticalToProteinFunctionDetail(Variant v, DisruptedSpliceSite dss) throws Exception {
		String chr = v.chr;
		if (chr.startsWith("chr"))
			chr = chr.substring("chr".length());
		FunctionalRegion.Result result = new FunctionalRegion.Result();
		
		if(!dss.isDisrupted)
		{
			//main splice site still functional
			result.isFunctional = false;//The altered region is not functional (actually not altered at all)
			result.description = "Affected splice site is still functional, variation have no effect on protein";
			return result;
		}
		
		int start, end;
		if (dss.crypticSpliceSite.exists && dss.preservesReadingFrame) {
			int exonId = dss.exonSkipping.skippedExonId - 1;//why we use skippedExonId here??? this is the case of cryptic splice site usage, not exon skipping
			if (dss.transcript.forwardStrand) {
				if (dss.type.equals("acceptor")) {
					start = dss.transcript.exonStarts[exonId];
					end = dss.crypticSpliceSite.pos;
				} else {
					start = dss.crypticSpliceSite.pos;
					end = dss.transcript.exonEnds[exonId];
				}
			} else {
				if (dss.type.equals("acceptor")) {
					start = dss.transcript.exonStarts[dss.transcript.exonStarts.length - 1 - exonId];
					end = dss.crypticSpliceSite.pos;
				} else {
					start = dss.crypticSpliceSite.pos;
					end = dss.transcript.exonEnds[dss.transcript.exonStarts.length - 1 - exonId];
				}
			}
			if (start >= end)//cryptic splice site leads to exon extension (not deletion)
			{
				result.isFunctional = false;
				result.description = "NA";
				return result;
			}
		} else if (dss.crypticSpliceSite.exists && !dss.preservesReadingFrame) {
			// ???I don't understand this part
			// TODO: new stop codon position
			if (dss.transcript.forwardStrand) {
				start = dss.crypticSpliceSite.pos;
				end = dss.transcript.cdsEnd;
			} else {
				start = dss.transcript.cdsStart;
				end = dss.crypticSpliceSite.pos;
			}
		} else if (dss.exonSkipping.occurs) {
			int exonId = dss.exonSkipping.skippedExonId - 1;
			if (dss.transcript.forwardStrand) {
				start = dss.transcript.exonStarts[exonId];
				end = dss.transcript.exonEnds[exonId];
			} else {
				start = dss.transcript.exonStarts[dss.transcript.exonStarts.length - 1 - exonId];
				end = dss.transcript.exonEnds[dss.transcript.exonEnds.length - 1 - exonId];
			}

		} else {
			//should not become here
			throw new IllegalStateException();
		}

		FunctionalRegion fr = new FunctionalRegion();
		fr.init(context);
		return fr.getFunctionalRegion(chr, start, end);
	}
}
