package ru.biosoft.mutationeffect;

import java.util.List;

import ru.biosoft.mutationeffect.VariantAttributeCalculator.Result;

public class Main {
	public static void main(String[] args) throws Exception {
		Main main = new Main();
		main.run(args);
	}
	
	private AppContext context;
	
	public void run(String[] args) throws Exception
	{
		createContextForCommandLineApp(args);
		CalculatorRegistry registry = new CalculatorRegistry();
		List<Variant> variants = loadVariants();
		List<Result> results = calculateAttributes(variants, registry.getCalculators());
		writeResults(results);
	}
	

	private AppContext createContextForCommandLineApp(String[] args) {
		// TODO Auto-generated method stub
		return null;
	}
	
	private List<Variant> loadVariants() {
		// TODO Auto-generated method stub
		return null;
	}
	

	private List<Result> calculateAttributes(List<Variant> variants,
			List<VariantAttributeCalculator> calculators) {
		// TODO Auto-generated method stub
		return null;
	}

	private void writeResults(List<Result> results) {
		// TODO Auto-generated method stub
		
	}

	

}
