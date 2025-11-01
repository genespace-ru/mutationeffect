package ru.biosoft.mutationeffect.data;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.data.autopvs1.GenesAutoPVS1Orig;

public abstract class Data {
	public abstract void init(AppContext appContext) throws Exception;
	public abstract void load() throws Exception;
	

	public static <T extends Data> T getData(Class<T> dataClass, AppContext appContext) throws Exception {
		
		Data data = appContext.dataCache.computeIfAbsent(dataClass.getName(), k->{
			appContext.getLogger().info("Loading data into " + dataClass.getName());
			T res;
			try {
				res = dataClass.newInstance();
				res.init(appContext);
				res.load();
			} catch (Exception e) {
				throw new RuntimeException(e);
			}
			
			return res;
		});
		
		return (T)data;
	}
	
	
	static void test() throws Exception
	{
		Genome genome = Data.getData(Genome.class, AppContext.testContext());
		byte nt10 = genome.chromosomes.get("chr1")[10];
		Data.getData(GenesAutoPVS1Orig.class, AppContext.testContext());
	}
}
