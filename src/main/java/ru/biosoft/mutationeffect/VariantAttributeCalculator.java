package ru.biosoft.mutationeffect;

import java.util.ArrayList;
import java.util.Collections;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

//Child classes should override one of calculate or calculateBatch
public abstract class VariantAttributeCalculator {
	public void init(AppContext context) throws Exception {}
	
	//calculate Variant attributes and add them to Result
	//Result can be used in calculate method to fetch other variant attributes
	public void calculate(Variant v, Result r) throws Exception
	{
		calculateBatch(Collections.singletonList(v), Collections.singletonList(r));
	}
	
	//Sometimes it is more convenient to calculate attributes for all variants at once 
	public void calculateBatch(List<Variant> vs, List<Result> rs) throws Exception
	{
		for(int i = 0; i < vs.size(); i++)
			calculate(vs.get(i), rs.get(i));
	}
	
	public static class Result
	{
		public List<VariantAttribute<?>> variantAttributes = new ArrayList<>();
		public <T> T get(String name)
		{
			VariantAttribute<T> res = null;
			for(VariantAttribute<?> a : variantAttributes)
			{
				if(a.name.equals(name))
				{
					if(res != null)
						throw new IllegalStateException("Duplicate attr " + name);
					res = (VariantAttribute<T>) a;
				}
			}
			return res.value;
		}
		
		public <T> List<T> getAll(String name)
		{
			List<T> results = new ArrayList<>();
			for(VariantAttribute<?> a : variantAttributes)
			{
				if(a.name.equals(name))
					results.add((T) a.value);
			}
			return results;
		}
	}
	
	public abstract String[] getCalculatedAttributeNames();
	
	//Attributes required for this calculator
	protected Set<String> requiredAttributes = new HashSet<>();
	public Set<String> getRequiredAttributes() {
		return requiredAttributes;
	}
	//should be called in init
	protected void require(String attrName) {
		requiredAttributes.add(attrName);
	}
	
}
