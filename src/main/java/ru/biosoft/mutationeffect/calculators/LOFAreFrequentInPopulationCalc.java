package ru.biosoft.mutationeffect.calculators;

import java.util.List;

import javax.json.Json;
import javax.json.JsonObject;
import javax.json.JsonValue;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.JSONSerializable;
import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.VariantAttribute;
import ru.biosoft.mutationeffect.VariantAttributeCalculator;
import ru.biosoft.mutationeffect.calculators.vep.VEPCalculator;
import ru.biosoft.mutationeffect.calculators.vep.VEPResult;
import ru.biosoft.mutationeffect.data.BedFile;
import ru.biosoft.mutationeffect.data.Data;
import ru.biosoft.mutationeffect.data.autopvs1.ExonLOFPopMax;

public class LOFAreFrequentInPopulationCalc extends VariantAttributeCalculator {

	public static final String ATTR_NAME = "LOF_are_frequent_in_population";
	
	//Data
	ExonLOFPopMax exonLOFPopMax;
	
	@Override
	public void init(AppContext context) throws Exception {
		require(VEPCalculator.ATTR_NAME);
		exonLOFPopMax = Data.getData(ExonLOFPopMax.class, context);
	}
	
	@Override
	public void calculate(Variant v, Result r) throws Exception {
		for(VariantAttribute<?> attr : r.variantAttributes)
			if(attr.name.equals(VEPCalculator.ATTR_NAME))
			{
				VEPResult vepResult = (VEPResult) attr.value;
				LOFAreFrequentInPopulation result = getExonLOFPopmaxInfo(vepResult);
				r.variantAttributes.add(new VariantAttribute<>(ATTR_NAME, result));
			}
	}
	
	
	@Override
	public String[] getCalculatedAttributeNames() {
		return new String[] {ATTR_NAME};
	}
	
	static class LOFAreFrequentInPopulation implements JSONSerializable
	{
		boolean value;
		String desc;
		@Override
		public JsonValue toJSON() {
			return Json.createObjectBuilder()
					.add("value", value)
					.add("description", desc)
					.build();
		}
		@Override
		public void fromJSON(JsonValue json) {
			JsonObject obj = json.asJsonObject();
			value = obj.getBoolean("value");
			desc = obj.getString("description");
		}
	}
	
	private LOFAreFrequentInPopulation getExonLOFPopmaxInfo(VEPResult r) {
		LOFAreFrequentInPopulation res = new LOFAreFrequentInPopulation();
		int start = r.variant.pos - 5;
		int end = r.variant.pos + 5;
		String chrom = r.variant.chr;
		if(!chrom.startsWith("chr"))
			chrom = "chr"+ r.variant.chr;
		List<BedFile.Item> items = exonLOFPopMax.data.index.queryOverlapping(chrom, start, end-1);
		if(items.size() > 0)
		{
			BedFile.Item item = items.get(0);//Use only one match???
			String[] lof_list = item.name.split("[|]");
		    int lof_num = lof_list.length - 1;
		    double sum_freq = 0;
		    for(int i = 1; i < lof_list.length; i++)
		    	sum_freq += Double.parseDouble( lof_list[i].split(":")[1]);
		    String[] parts = lof_list[1].split(":");
		    String max_lof = parts[0];
		    String max_freq = parts[1];
		    parts = lof_list[0].split("[.]");
		    String transcript = parts[0];
		    String version = parts[1];
		    String exon = parts[2];
		    if(Double.parseDouble(max_freq) > 0.001)
		    {
		    	res.value = true;
		    	res.desc = "Maximum LOF population frequency in exon "+exon+" of "+transcript+"."+version+" is "
		    			+ "<a href=\"https://gnomad.broadinstitute.org/variant/"+max_lof+"\">"+max_freq+"</a>, "
		    			+ "higher than the threshold (0.1%) we pre-defined.";
		    	return res;
		    }else
		    {
		    	res.value = false;
		    	res.desc = "Maximum LOF population frequency in exon "+exon+" of "+transcript+"."+version+" is "
		    			+ "<a href=\"https://gnomad.broadinstitute.org/variant/"+max_lof+"\">"+max_freq+"</a>, "
		    			+ "lower than the threshold (0.1%) we pre-defined.";
		    }
		}
		else
		{
			res.value = false;
			res.desc = "No LOF variant is found or the LOF variant dosen't exist in gnomAD.";
		}

		return res;
	}

}
