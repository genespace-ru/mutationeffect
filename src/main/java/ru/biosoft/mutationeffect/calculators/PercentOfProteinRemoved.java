package ru.biosoft.mutationeffect.calculators;

import java.util.regex.Matcher;
import java.util.regex.Pattern;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.VariantAttribute;
import ru.biosoft.mutationeffect.VariantAttributeCalculator;
import ru.biosoft.mutationeffect.calculators.vep.VEPCalculator;
import ru.biosoft.mutationeffect.calculators.vep.VEPResult;

//Percent of protein removed due to stop gain or frameshift
//TODO: due to deletion and splicing
public class PercentOfProteinRemoved extends VariantAttributeCalculator {
	
	public static final String ATTR_NAME = "PercentOfProteinRemoved";//double
	
	private AppContext context;

	@Override
	public void init(AppContext context) throws Exception {
		require(VEPCalculator.ATTR_NAME);
		this.context = context;
	}
	
	@Override
	public void calculate(Variant v, Result r) throws Exception {
		for(VariantAttribute<?> attr : r.variantAttributes)
			if(attr.name.equals(VEPCalculator.ATTR_NAME))
			{
				VEPResult vep = (VEPResult) attr.value;
				if(vep.vepConsequence.equals("stop_gained") && !vep.vepConsequence.equals("frameshift"))
					continue;
				
				 Pattern pattern = Pattern.compile("p[.][^0-9]+([0-9]+)([^0-9]+fs)?([*]|X|Ter)([0-9]+)?");
				 //What about stop loss due to frameshift???
				 Matcher matcher = pattern.matcher(vep.hgvs_p);
				 int codon_offset = -1;
				 if(matcher.find())
				 {
					 codon_offset = Integer.parseInt(matcher.group(1));
				 }else
				 {
					 context.getLogger().warning("Can not parse hgvs_p=" + vep.hgvs_p);
					 continue;
				 }
				 
				 int codon_length = vep.transcript.getCDSLength() / 3;
				 double percent = ((double)codon_length - codon_offset) * 100 / codon_length;
				 
				 r.variantAttributes.add(new VariantAttribute<>(ATTR_NAME, percent));
			}
	}
	
	@Override
	public String[] getCalculatedAttributeNames() {
		return new String[] {ATTR_NAME};
	}

}
