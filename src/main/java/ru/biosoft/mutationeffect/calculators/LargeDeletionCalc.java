package ru.biosoft.mutationeffect.calculators;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.VariantAttributeCalculator;
import ru.biosoft.mutationeffect.data.Data;
import ru.biosoft.mutationeffect.data.gene.Genes;

//According to PVS1 paper we should handle specifically "Single exon to full gene" deletion 
public class LargeDeletionCalc extends VariantAttributeCalculator {
	
	private Genes genes;
	
	@Override
	public void init(AppContext context) throws Exception {
		genes = Data.getData(Genes.class, context);
	}
	
	@Override
	public String[] getCalculatedAttributeNames() {
		// TODO Auto-generated method stub
		return null;
	}

	@Override
	public void calculate(Variant v, Result r) throws Exception {
		
		// TODO Auto-generated method stub
		
	}

	

}
